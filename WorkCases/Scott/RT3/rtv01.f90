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

  REAL (pr) :: peakchange, Amp_in, Dfac, alphcoef, mytol, maxMa, lammag, layertop, layerbot
  REAL (pr) :: Tconst, Pint, Ptop, newtontol, Amp, nold, gammR, Y_Xhalf
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: pureX, pureY, pureR, pureg, puregamma, YR
  REAL (pr) :: e0top, e0bot, rho0top, drho0top, rho0bot, drho0bot, rhoetopBC, rhoebotBC, rhoetop, rhoebot 
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: lams, Y0top, Y0bot, rhoYtopBC, rhoYbotBC, rhoYtop, rhoYbot, Lxyz
  REAL (pr), DIMENSION (2) :: rhoYg, drho0, dP0, c0, P0
  REAL (pr), ALLOCATABLE, DIMENSION (:) ::  mu_in, kk_in, cp_in, MW_in, gamm  
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: bD_in, gr_in
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: globalY
  REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: bndvals
  INTEGER :: n_var_pressure  ! start of pressure in u array
  REAL (pr) :: Re, Rebnd, Pra, Sc, Fr, Ma, At, icerfdelta, ictanhdelta, threshforpts, dellen
  INTEGER :: Nspec, methpdic, methpd, mykry, mylen, curspec
  INTEGER :: nden, neng, nprs, ndpx, nboy, nher, BCver, ICver, ptsacross, j_ptsacross, delpts
  INTEGER :: limitj_pts, minpts, Linsdu
  REAL (pr), ALLOCATABLE, DIMENSION (:) :: ks
  INTEGER, ALLOCATABLE :: nvel(:), nspc(:), nmen(:) 
  LOGICAL, PARAMETER :: NS=.TRUE. ! if NS=.TRUE. - Navier-Stoke, else Euler
  LOGICAL, PARAMETER :: NSdiag=.TRUE. ! if NSdiag=.TRUE. - use viscous terms in user_rhs_diag
  INTEGER, PARAMETER :: myndt=7  ! number of data values to write every time step
  LOGICAL :: GRAV, doicdiff, pertdoicdiff, diffalldir, pertdiffalldir, stepic, pertstepic, pertuseX, pertuseY, useLins, shiftp
  LOGICAL :: adaptAt, AmpisInt, perturbIC, useerf, pertuseerf, hydropic, hydroln, compdelta
  LOGICAL :: usedellen, useminpts, evolBC, buffBC, cnvtBC
  LOGICAL :: polybuff, pertchar, polyconv, usewall, lvlbuff, modwallvals, pertcnvt, dozeroFlux, pBrink, PLpinf
  REAL (pr) :: buffBeta, buffU0, buffSig, buffDomFrac, buffOff, buffFac, pBcoef, pBsig
  LOGICAL :: hydroerr, savebuoys, Ypert, ppert, upert, rhopert
  LOGICAL :: adaptMagVort, saveMagVort, adaptComVort, saveComVort, adaptMagVel, saveMagVel, adaptNormS, saveNormS  !4extra - this whole line
  LOGICAL :: same_filename, erase_old, domean
  CHARACTER (LEN=64)  ::  stat_filebase
  INTEGER :: nmvt, ncvt(3), nmvl, nnms  !4extra - this whole line
  REAL (pr) :: layerthresh, Lczn, tfacczn, itfacczn, itczn, tczn, cczn, czn_min, czn_max
  LOGICAL :: modczn, cuttop, cutbot, splitFBpress, stepsplit, hydrofull, hydropfullit
  REAL (pr) :: cuttopat, cutbotat, waitrat
  INTEGER :: LODIit
  LOGICAL :: dobuffRe, buffRe, buffRewait

CONTAINS

   SUBROUTINE  user_setup_pde ( VERB ) 
    IMPLICIT NONE
    LOGICAL, OPTIONAL :: VERB         ! print debug info
    INTEGER :: i, l   !4extra
    CHARACTER(LEN=8) :: specnum  !4extra
    IF (par_rank.EQ.0) THEN
       PRINT * ,''
       PRINT *, '**********************Setting up PDE*****************'
       PRINT * ,'CASE: Rayleigh-Taylor Instability '
       PRINT *, '*****************************************************'
    END IF

    n_integrated = dim + 1 + Nspec      
    n_time_levels = 1  !--3 time levels

    n_var_time_levels = n_time_levels * n_integrated !--Number of equations (2D velocity at two time levels)

    n_var_additional = 1
    IF (domean) n_var_additional = n_var_additional + n_integrated + 1
    IF (savebuoys) n_var_additional = n_var_additional + 2
    IF (hydroerr) n_var_additional = n_var_additional + 1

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
    IF (ALLOCATED(nmen)) DEALLOCATE(nmen)

    ALLOCATE(nvel(dim),nspc(Nspec-1),nmen(dim+2+Nspec))

    nden = 1
    DO i=1,dim 
       nvel(i) = i+1
    END DO
    neng = dim+2
    DO i=1,Nspec-1
       nspc(i) = dim+2+i
    END DO
    nprs = dim+2+Nspec

    nmen(:) = nprs
    IF (domean) THEN
       DO i = 1,nprs
          nmen(i) = i + nprs
       END DO
    END IF

    IF (savebuoys) THEN
       ndpx = nmen(nprs) + 1
       nboy = nmen(nprs) + 2
    ELSE
       ndpx = nmen(nprs)
       nboy = nmen(nprs)
    END IF

    IF (hydroerr) THEN
       nher = nboy + 1
    ELSE
       nher = nboy + 1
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
    
    IF (domean) THEN
       WRITE (u_variable_names(nmen(nden)), u_variable_names_fmt) 'Mean_Density  '
       WRITE (u_variable_names(nmen(nvel(1))), u_variable_names_fmt) 'Mean_X-Mom  '
       WRITE (u_variable_names(nmen(nvel(2))), u_variable_names_fmt) 'Mean_Y-Mom  '
       IF (dim.eq.3) WRITE (u_variable_names(nmen(nvel(3))), u_variable_names_fmt) 'Mean_Z-Mom  '
       WRITE (u_variable_names(nmen(neng)), u_variable_names_fmt) 'Mean_E  '
       DO l=1,Nspec-1      
          WRITE (specnum,'(I8)') l          
          WRITE (u_variable_names(nmen(nspc(l))), u_variable_names_fmt) TRIM('Mean_Scalar_'//ADJUSTL(TRIM(specnum)))//'  '
       END DO
       WRITE (u_variable_names(nmen(nprs)), u_variable_names_fmt) 'Mean_Press  '
    END IF

    IF (savebuoys) THEN
       WRITE (u_variable_names(ndpx), u_variable_names_fmt) 'dPdx  '
       WRITE (u_variable_names(nboy), u_variable_names_fmt) 'Buoy  '
    END IF
    
    IF (hydroerr)  WRITE (u_variable_names(nher), u_variable_names_fmt) 'HydErr  '
    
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
    n_var_adapt(1:n_integrated+1,1)     = .TRUE. !--After first time step adapt on 

    n_var_adapt(neng,0)                = .FALSE. !no adaptation on energy
    n_var_adapt(neng,1)                = .FALSE. !no adaptation on energy

    !n_var_adapt(nvel(1):nvel(dim),0)                = .FALSE. !no adaptation on velocity
    !n_var_adapt(nvel(1):nvel(dim),1)                = .FALSE. !no adaptation on velocity

    n_var_adapt(nden,0)                = .FALSE. !no adaptation on density
    n_var_adapt(nden,1)                = .FALSE. !no adaptation on density

    !n_var_adapt(nspc(1):nspc(Nspec-1),0)                = .FALSE. !no adaptation on scalar
    !n_var_adapt(nspc(1):nspc(Nspec-1),1)                = .FALSE. !no adaptation on scalar

    n_var_adapt(nprs,0)                = .FALSE. !no adaptation on pressure
    n_var_adapt(nprs,1)                = .FALSE. !no adaptation on pressure

    IF (domean) n_var_adapt(nmen(1):nmen(nprs),:) = n_var_adapt(1:nprs,:)

    !IF (savebuoys) n_var_adapt(ndpx,:) = .TRUE.
    !IF (savebuoys) n_var_adapt(nboy,:) = .TRUE.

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

    IF (domean) n_var_interpolate(nmen(:),:) = .TRUE.

    IF (savebuoys) n_var_interpolate(ndpx,:) = .TRUE.
    IF (savebuoys) n_var_interpolate(nboy,:) = .TRUE.

    IF (hydroerr) n_var_interpolate(nher,:) = .TRUE.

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

    !IF (domean) n_var_save(nmen(1):nmen(nprs)) = .TRUE.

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


    IF (par_rank.EQ.0) THEN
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
    END IF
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
    INTEGER, DIMENSION(nlocal) :: iloc
   ! 
   ! User defined variables
   !
    REAL (pr) :: pudu(nlocal,3,Nspec)
    REAL (pr) :: mycp, myR, mygamm, zdiff, mygr, tempuse, pshift, minzdiff
    REAL (pr) :: ntem, iterdiff, initdiff, mydel, curtau, fofn, deln, delnold, delfofn
    REAL (pr) :: tempdel, Xtopg, Xbotg, Xdelta, layerwidth
    REAL (pr) :: diffdt, difft, curt, actdellen
    REAL (pr), DIMENSION (Nspec) :: myF, myG, myA
    REAL (pr), DIMENSION (2,Nspec) :: lamda
    REAL (pr), DIMENSION (dim) :: delxyz
    REAL (pr), DIMENSION (Nspec-1,nlocal,dim) :: du
    REAL (pr), DIMENSION (Nspec-1,nlocal,dim) :: d2u
    REAL (pr), DIMENSION(nlocal) :: Xvals, zdiffs, zdiffsm
    INTEGER :: myiter, bigi
    INTEGER :: Nt, tstp, minzloc, j_del
    INTEGER, PARAMETER :: methdiff=1, IDdiff=01, meth=1
    REAL (pr) :: topbnd, botbnd, buffsize    
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    INTEGER :: mynwlt_global

          CALL get_all_local_h (h_arr)

     !___________________________USE THIS FOR LABELING___________________________

     !^^^^^^^^^^^^^^^^^^^^^^^^^^^USE THIS FOR LABELING^^^^^^^^^^^^^^^^^^^^^^^^^^^
     pureX(1)=1.0_pr-peakchange
     pureX(2)=1.0_pr-pureX(1)
     pureY(:)=MW_in(1)*pureX(:)/(MW_in(1)*pureX(:) + MW_in(2)*(1.0_pr-pureX(:)))
     pureg(:)=pureY(:)*gr_in(1)+(1.0_pr-pureY(:))*gr_in(2)
     pureR(:)=pureY(:)/MW_in(1)+(1.0_pr-pureY(:))/MW_in(2)
     puregamma(:)=pureY(:)*cp_in(1)+(1.0_pr-pureY(:))*cp_in(2)  !cp
     puregamma(:)=puregamma(:)/(puregamma(:)-pureR(:))  !gamma=cp/(cp-R)
     c0(:)=DSQRT(puregamma(:)*pureR(:)*Tconst)
     Y_Xhalf = MW_in(1)/SUM(MW_in(1:Nspec))

     IF (par_rank.EQ.0) THEN
        PRINT *,'MW_in:', MW_in
        PRINT *,'cp_in:', cp_in
        PRINT *,'gamm: ', gamm
        PRINT *,'At:   ', At
        PRINT *,'pureX:', pureX
        PRINT *,'pureY:', pureY
        PRINT *,'Y_Xhalf:', Y_Xhalf
        PRINT *,'pureR:', pureR
        PRINT *,'pureg:', pureg
        PRINT *,'puregamma:', puregamma
     END IF

  IF (IC_restart ) THEN !in the case of restart
    !if restarts - DO NOTHING
  ELSE IF (IC_from_file) THEN  ! Initial conditions read from data file 
    !
    ! Modify appropriate values
    !
  ELSE
     hydrofull = .FALSE.
     IF (compdelta) THEN
        j_del = j_ptsacross
        IF (limitj_pts == 4) j_del=MIN(j_ptsacross,j_lev)
        IF (limitj_pts == 3) j_del=MIN(j_ptsacross,j_lev_init)
        IF (limitj_pts == 2) j_del=MIN(j_ptsacross,j_mx)
        IF (limitj_pts == 1) j_del=MIN(j_ptsacross,j_mx-1)
        IF (usedellen) THEN
           IF (useminpts) j_del=MIN(j_del,j_lev)
           ptsacross = CEILING(dellen*REAL(mxyz(1)*2**(j_del-1),pr)/Lxyz(1)) + 1  !p-1 is number of intervals
           IF (useminpts) ptsacross = MAX(ptsacross,minpts)
        END IF
        actdellen = REAL(ptsacross-1,pr)*Lxyz(1)/REAL(mxyz(1)*2**(j_del-1),pr)
        IF (par_rank.EQ.0) THEN
           PRINT *, ' ptsacross=', ptsacross
           PRINT *, ' dellen=', dellen
           PRINT *, ' actual dellen=', actdellen
           PRINT *, ' j_lev=', j_lev
           PRINT *, ' j_del=', j_del
        END IF
        CALL deltapts(j_del,tempdel,1,ptsacross)
        icerfdelta=tempdel
        CALL deltapts(j_del,tempdel,0,ptsacross)
        ictanhdelta=tempdel
     END IF

     !___________________________Finding n___________________________
     nold=10.0_pr
     iterdiff=10.0_pr
     mydel=1.0e-8_pr
     myiter=1
     curtau=0.1_pr
     IF (par_rank.EQ.0) PRINT *,'ENTERING MY NEWTON METHOD FOR n... ','n=',nold
     DO WHILE (iterdiff>newtontol)
        DO bigi=1,2
           ntem=nold
           IF (bigi.eq.1) ntem=ntem+mydel 

           !************n=f(n) starts here for given ntem resulting fofn****************
 
           DO j=1,Nspec
              lamda(:,j)=pureg(j)/2.0_pr/Tconst/pureR(j)    
              tempuse = 1.0_pr + ntem**2/lammag**2/puregamma(j)/Tconst/pureR(j) + &
                        (puregamma(j)-1.0_pr)/puregamma(j)/pureR(j)/Tconst*(pureg(j)/ntem)**2 + &
                        (pureg(j)/2.0_pr/lammag/Tconst/pureR(j))**2
              lamda(1,j)=lamda(1,j)+lammag*DSQRT(tempuse) 
              lamda(2,j)=lamda(2,j)-lammag*DSQRT(tempuse) 
           END DO
      
           myG(1)=lamda(1,1)*DEXP(-lamda(1,1)*xyzlimits(2,1))-lamda(2,1)*DEXP(-lamda(2,1)*xyzlimits(2,1))
           myF(1)=           DEXP(-lamda(1,1)*xyzlimits(2,1))-           DEXP(-lamda(2,1)*xyzlimits(2,1))
           myG(2)=lamda(1,2)*DEXP(-lamda(1,2)*xyzlimits(1,1))-lamda(2,2)*DEXP(-lamda(2,2)*xyzlimits(1,1))
           myF(2)=           DEXP(-lamda(1,2)*xyzlimits(1,1))-           DEXP(-lamda(2,2)*xyzlimits(1,1))
           myA(1)=ntem**2/pureR(1)/Tconst+lammag**2*puregamma(1)
           myA(2)=ntem**2/pureR(2)/Tconst+lammag**2*puregamma(2)

           IF (BCver<0) THEN
              myF(:) = 1.0_pr
              myG(1)   = lamda(2,1)
              myG(2)   = lamda(1,2)
           END IF

           fofn=lammag**2*myF(1)*myF(2)*(pureg(1)*puregamma(1)*myA(2)/pureR(1) - pureg(2)*puregamma(2)*myA(1)/pureR(2)) / &
                (puregamma(2)/pureR(2)*myG(2)*myA(1)*myF(1)-puregamma(1)/pureR(1)*myG(1)*myA(2)*myF(2)) - ntem**2
           !fofn =  Pint/pureR(1)/Tconst*pureg(1)*Ma**2/Fr**2/c0(1)**2/(lammag**2+Ma**2*ntem**2/c0(1)**2) - &
           !        Pint/pureR(2)/Tconst*pureg(2)*Ma**2/Fr**2/c0(2)**2/(lammag**2+Ma**2*ntem**2/c0(2)**2) - &
           !        Pint/pureR(1)/Tconst *    myG(1)/myF(1)    /       (lammag**2+Ma**2*ntem**2/c0(1)**2) + &
           !        Pint/pureR(2)/Tconst *    myG(2)/myF(2)   /        (lammag**2+Ma**2*ntem**2/c0(2)**2) - &
           !        Pint/pureR(1)/Tconst*pureg(1)/Fr**2/ntem**2 + Pint/pureR(2)/Tconst*pureg(2)/Fr**2/ntem**2 
           !fofn =  pureg(1)/pureR(1)*Ma**2/Fr**2/c0(1)**2/(lammag**2+Ma**2*ntem**2/c0(1)**2) - &
           !        pureg(2)/pureR(2)*Ma**2/Fr**2/c0(2)**2/(lammag**2+Ma**2*ntem**2/c0(2)**2) - &
           !        myG(1)/myF(1)/pureR(1)   /        (lammag**2+Ma**2*ntem**2/c0(1)**2) + &
           !        myG(2)/myF(2)/pureR(2)   /        (lammag**2+Ma**2*ntem**2/c0(2)**2) - &
           !        pureg(1)/pureR(1)/Fr**2/ntem**2 + pureg(2)/pureR(2)/Fr**2/ntem**2 

           !IF (AmpisInt) THEN
           !   Amp=-Amp_in
           !ELSE
           !   Amp=-Amp_in/ntem
           !END IF
           !IF (BCver > 0) THEN            
           !   myA(1)=Amp*ntem*(DEXP(lamda(1,1)*(Amp-xyzlimits(2,1)))-DEXP(lamda(2,1)*(Amp-xyzlimits(2,1))))/myF(1)
           !   myA(2)=Amp*ntem*(DEXP(lamda(1,2)*(Amp-xyzlimits(1,1)))-DEXP(lamda(2,2)*(Amp-xyzlimits(1,1))))/myF(2)
           !   myG(1)=Amp*ntem*(lamda(1,1)*DEXP(lamda(1,1)*(Amp-xyzlimits(2,1)))-lamda(2,1)*DEXP(lamda(2,1)*(Amp-xyzlimits(2,1))))/myF(1)
           !   myG(2)=Amp*ntem*(lamda(1,2)*DEXP(lamda(1,2)*(Amp-xyzlimits(1,1)))-lamda(2,2)*DEXP(lamda(2,2)*(Amp-xyzlimits(1,1))))/myF(2)
           !ELSE
           !   myA(1)=Amp*ntem*DEXP(lamda(2,1)*Amp)
           !   myA(2)=Amp*ntem*DEXP(lamda(1,2)*Amp)
           !   myG(1)=Amp*ntem*lamda(2,1)*DEXP(lamda(2,1)*Amp)
           !   myG(2)=Amp*ntem*lamda(1,2)*DEXP(lamda(1,2)*Amp)
           !END IF
           !fofn = Pint*DEXP(-pureg(1)/Fr**2*Amp/pureR(1)/Tconst)*(1.0_pr + ntem/(lammag**2+ntem**2/c0(1)**2)/pureR(1)/Tconst*(pureg(1)/Fr**2/c0(1)**2*myA(1) - myG(1))) - &
           !       Pint*DEXP(-pureg(2)/Fr**2*Amp/pureR(2)/Tconst)*(1.0_pr + ntem/(lammag**2+ntem**2/c0(2)**2)/pureR(2)/Tconst*(pureg(2)/Fr**2/c0(2)**2*myA(2) - myG(2)))


           !************n=f(n)  ends  here for given ntem resulting fofn**************** 

           IF (bigi.eq.1) delfofn=fofn
        END DO
        deln=-fofn*mydel/(fofn-delfofn)  
        IF (myiter.ne.1) curtau = curtau*delnold/(delnold-deln)
        delnold=deln
        nold=deln*curtau+nold
        nold=ABS(nold)
        IF (nold < 1.0e-08) nold=nold*1.0e+09
        IF (myiter.eq.1) initdiff=ABS(deln)
        iterdiff=ABS(deln)/initdiff
        IF (ABS(deln)<1.0e-16) iterdiff=0.0_pr

        IF (par_rank.EQ.0) THEN
           PRINT *, 'During iter ', myiter, ' iterdiff/initdiff = ', iterdiff 
           PRINT *, 'initdiff=', initdiff, '  n=', nold
           PRINT *, 'tau=',curtau
        END IF
        myiter=myiter+1
     END DO
     IF (par_rank.EQ.0) PRINT *,'LEAVING  MY NEWTON METHOD FOR n... ','n=',nold

     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Finding n^^^^^^^^^^^^^^^^^^^^^^^^^^^

     DO bigi=1,Nspec
     !___________________________Setting up individual pressure___________________________
        pudu(:,1,bigi) = Pint*DEXP(-pureg(bigi)*x(:,1)/pureR(bigi)/Tconst)
        CALL hydroP(pudu(:,1,bigi),nlocal,bigi)
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Setting up individual pressure^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________u and Du pert___________________________
        IF (AmpisInt) THEN
           Amp=Amp_in
        ELSE
           Amp=Amp_in/nold
        END IF

        IF (perturbIC) THEN
           DO j=1,Nspec
              lamda(:,j)=pureg(j)/2.0_pr/Tconst/pureR(j)    
              tempuse = 1.0_pr + ntem**2/lammag**2/puregamma(j)/Tconst/pureR(j) + &
                        (puregamma(j)-1.0_pr)/puregamma(j)/pureR(j)/Tconst*(pureg(j)/ntem)**2 + &
                        (pureg(j)/2.0_pr/lammag/Tconst/pureR(j))**2
              lamda(1,j)=lamda(1,j)+lammag*DSQRT(tempuse) 
              lamda(2,j)=lamda(2,j)-lammag*DSQRT(tempuse) 
           END DO
      
           myF(1)=           DEXP(-lamda(1,1)*xyzlimits(2,1))-           DEXP(-lamda(2,1)*xyzlimits(2,1))
           myF(2)=           DEXP(-lamda(1,2)*xyzlimits(1,1))-           DEXP(-lamda(2,2)*xyzlimits(1,1))

           IF (BCver<0) THEN
              myF(:) = 1.0_pr
           END IF

           IF (BCver<0) THEN
              pudu(:,2,bigi) = DEXP(lamda(MOD(bigi,2)+1,bigi)*x(:,1)) !u^_1
              pudu(:,3,bigi) = lamda(MOD(bigi,2)+1,bigi)*DEXP(lamda(MOD(bigi,2)+1,bigi)*x(:,1)) !u^_1
           ELSE
              pudu(:,2,bigi) = (DEXP(lamda(1,bigi)*(x(:,1) - xyzlimits(MOD(bigi,2)+1,1))) - &
                                DEXP(lamda(2,bigi)*(x(:,1) - xyzlimits(MOD(bigi,2)+1,1))))/myF(bigi)  !u^_1
              pudu(:,3,bigi) = (lamda(1,bigi)*DEXP(lamda(1,bigi)*(x(:,1) - xyzlimits(MOD(bigi,2)+1,1))) - &
                                lamda(2,bigi)*DEXP(lamda(2,bigi)*(x(:,1) - xyzlimits(MOD(bigi,2)+1,1))))/myF(bigi)  !u^_1
           END IF
           pudu(:,2:3,bigi) = pudu(:,2:3,bigi)*Amp*nold
        END IF
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^u and Du pert^^^^^^^^^^^^^^^^^^^^^^^^^^^
     END DO

     !___________________________Setting up flat X and Y___________________________
        IF (ppert) THEN
           IF (AmpisInt) THEN
              Amp=Amp_in
           ELSE
              Amp=Amp_in/nold
           END IF
        ELSE
           Amp = 0.0_pr
        END IF
        CALL smoothX (u(:,nspc(1):nspc(Nspec-1)),nlocal,methdiff,IDdiff)
        u(:,neng)=u(:,nspc(1)) !storing X as energy        
        u(:,neng)=(u(:,neng)-peakchange)/(1.0_pr-2.0_pr*peakchange)  
                   !undo-ing the peakchange, to be used for discountinuous field solutions.
        u(:,nspc(1))=MW_in(1)*u(:,nspc(1))/(MW_in(1)*u(:,nspc(1))+MW_in(2)*(1.0_pr-u(:,nspc(1))))   !Y from X 
        IF (hydropfullit) THEN
           IF (ALLOCATED(globalY)) DEALLOCATE(globalY)
           ALLOCATE(globalY(1:nlocal))
           globalY(:) = u(:,nspc(1))
        END IF
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Setting up X and Y^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Getting full p and rho solutions___________________________
        CALL smoothpert (pudu(:,1,1),pudu(:,1,2),u(:,nprs),u(:,neng),nlocal,methdiff,IDdiff)  !p       
        IF (hydropfullit) THEN
           hydrofull = .TRUE.
           CALL hydroP(u(:,nprs),nlocal,bigi)
           hydrofull = .FALSE.
        END IF
        u(:,nden) = (1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2))/MW_in(Nspec)  !R
        DO i=1,Nspec-1
           u(:,nden) = u(:,nden) + u(:,nspc(i))/MW_in(i)
        END DO
        u(:,nden) = u(:,nprs)/u(:,nden)/Tconst !rho

        !IF (splitFBpress) THEN 
        !   CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, 1+BIASING_BACKWARD, 10, 1, 1, 1)
        !   u(:,nden) = du(1,:,1)
        !   CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, 1+BIASING_FORWARD , 10, 1, 1, 1)
        !   IF (stepsplit) THEN
        !      d2u(1,:,2) = 1.0_pr
        !      d2u(1,:,1) = (SIGN(d2u(1,:,2), u(:,nspc(1)) - Y_Xhalf) + 1.0_pr)/2.0_pr
        !   ELSE
        !      d2u(1,:,1) = u(:,neng) 
        !   END IF
        !   du(1,:,1) = d2u(1,:,1)*u(:,nden) + (1.0_pr - d2u(1,:,1))*du(1,:,1)
        !ELSE
        !   CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, 1, 10, 1, 1, 1)
        !END IF
        !DO i=1,nlocal
        !    mygr=gr_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
        !    DO j=1,Nspec-1
        !       mygr=mygr+gr_in(j)*u(i,nspc(j))
        !    END DO
        !    u(:,nden) = -du(1,:,1)/mygr
        !END DO

        IF (ppert) THEN
           DO j=1,Nspec
              DO i=1,nlocal
                 u(i,nvel(j)) = -pudu(i,1,j)/pureR(j)/Tconst * &
                                ( lammag**2/nold/(lammag**2 + nold**2/c0(j)**2)*(pudu(i,2,j)*pureg(j)/c0(j)**2 - pudu(i,3,j)) + &
                                  pudu(i,3,j)/nold - pudu(i,2,j)/nold*pureg(j)/pureR(j)/Tconst ) * &
                                PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))
              END DO
           END DO
           CALL smoothpert (u(:,nvel(1)),u(:,nvel(2)),u(:,nprs),u(:,neng),nlocal,methdiff,IDdiff)         
           u(:,nden) = u(:,nden) + u(:,nprs)           
           DO j=1,Nspec
              DO i=1,nlocal
                 u(i,nvel(j)) = nold/(lammag**2 + nold**2/c0(j)**2)*pudu(i,1,j)/pureR(j)/Tconst * &
                                (pudu(i,2,j)*pureg(j)/c0(j)**2 - pudu(i,3,j)) * &
                                PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))
              END DO
           END DO
           CALL smoothpert (pudu(:,1,1)+u(:,nvel(1)),pudu(:,1,2)+u(:,nvel(2)),u(:,nprs),u(:,neng),nlocal,methdiff,IDdiff)         
        END IF
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Getting full p and rho solutions^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Getting full velocity solutions___________________________
        IF (upert) THEN
         DO bigi=2,dim
           DO j=1,Nspec
              DO i=1,nlocal
                 d2u(1,i,j) = lams(bigi-1)/(lammag**2 + nold**2/c0(j)**2) * (pudu(i,2,j)*pureg(j)/c0(j)**2 - pudu(i,3,j)) *PRODUCT(DSIN(x(i,2:dim)*lams(1:dim-1)))
              END DO
           END DO
           CALL smoothpert (d2u(1,:,1),d2u(1,:,2),u(:,nvel(bigi)),u(:,neng),nlocal,methdiff,IDdiff)         
         END DO
           DO j=1,Nspec
              DO i=1,nlocal
                 pudu(i,2,j) = pudu(i,2,j)*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))
              END DO
           END DO
           CALL smoothpert (pudu(:,2,1),pudu(:,2,2),u(:,nvel(1)),u(:,neng),nlocal,methdiff,IDdiff)         
        ELSE
           u(:,nvel(1):nvel(dim)) = 0.0_pr
        END IF
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Getting full velocity solutions^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Setting up perturbed X and Y___________________________

     IF (Ypert .AND. NOT(ppert)) THEN
        IF (AmpisInt) THEN
           Amp=Amp_in
        ELSE
           Amp=Amp_in/nold
        END IF
        CALL smoothX (u(:,nspc(1):nspc(Nspec-1)),nlocal,methdiff,IDdiff)
        u(:,neng)=u(:,nspc(1)) !storing X as energy        
        u(:,neng)=(u(:,neng)-peakchange)/(1.0_pr-2.0_pr*peakchange)  
                   !undo-ing the peakchange, to be used for discountinuous field solutions.
        u(:,nspc(1))=MW_in(1)*u(:,nspc(1))/(MW_in(1)*u(:,nspc(1))+MW_in(2)*(1.0_pr-u(:,nspc(1))))   !Y from X 
        IF (rhopert) THEN
           u(:,nden) = 0.0_pr
           DO i=1,Nspec-1
              u(:,nden) = u(:,nden) + u(:,nspc(i))/MW_in(i)
           END DO
           u(:,nden) = u(:,nden) + (1.0_pr-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2))/MW_in(Nspec)  !R
           u(:,nden) = u(:,nprs)/u(:,nden)/Tconst !rho
        END IF
     END IF
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Setting up perturbed X and Y^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Finalizing all variables___________________________
     DO i=1,nlocal
        mycp=(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))))*cp_in(Nspec) 
        myR =(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))))/MW_in(Nspec) 
        DO j=1,Nspec-1
           mycp=mycp+cp_in(j)*u(i,nspc(j))
           myR =myR +u(i,nspc(j))/MW_in(j)
        END DO
        u(i,neng)=u(i,nden)*SUM(u(i,nvel(1):nvel(dim))**2)*0.5_pr+u(i,nprs)*(mycp/myR-1.0_pr)  !rhoe
     END DO
     DO j=1,dim
        u(:,nvel(j))=u(:,nvel(j))*u(:,nden)  !rho*u_i
     END DO
     DO j=1,Nspec-1
        u(:,nspc(j))=u(:,nspc(j))*u(:,nden)  !rho*Y_l
     END DO 

    IF (hydroerr) THEN
       CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, 2*methpd+1, 10, 1, 1, 1)  !dp/dx
       DO i=1,nlocal
           mygr=0.0_pr
           DO j=1,Nspec-1
              mygr=mygr+gr_in(j)*u(i,nspc(j))
           END DO
           mygr=mygr+gr_in(Nspec)*(u(i,nden)-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
          u(i,nher) = du(1,i,1) + mygr
       END DO
    END IF

     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Finalilzing all variables^^^^^^^^^^^^^^^^^^^^^^^^^^^

     !___________________________Calculating and saving mean state___________________________
     IF (domean) CALL meanP (u(:,nmen(1):nmen(nprs)),nlocal,ne_local)
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Calculating and saving mean state^^^^^^^^^^^^^^^^^^^^^^^^^^^
  END IF

     !___________________________Zero Order Quantities___________________________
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
                   u(i,nden) = bndvals(nden,1)*DEXP(-pureg(2)/pureR(2)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,1)))
                   u(i,nprs) = u(i,nden)*pureR(2)*Tconst
                ELSE IF (x(i,1)>topbnd) THEN
                   u(i,nden) = bndvals(nden,2)*DEXP(-pureg(1)/pureR(1)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,2)))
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

          IF (par_rank.EQ.0) PRINT *, 'Top location:', x(minzloc,:)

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

         IF (par_rank.EQ.0) THEN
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
         END IF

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
             bndvals(nprs,1)=bndvals(neng,1) / &
                      ( (SUM(bndvals(nspc(1):nspc(Nspec-1),1)*cp_in(1:Nspec-1))+(bndvals(nden,1)-SUM(bndvals(nspc(1):nspc(Nspec-1),1)))*cp_in(Nspec)) / &
                        (SUM(bndvals(nspc(1):nspc(Nspec-1),1)/MW_in(1:Nspec-1))+(bndvals(nden,1)-SUM(bndvals(nspc(1):nspc(Nspec-1),1)))/MW_in(Nspec)) - 1.0_pr )
             bndvals(nprs,2)=bndvals(neng,2) / &
                      ( (SUM(bndvals(nspc(1):nspc(Nspec-1),2)*cp_in(1:Nspec-1))+(bndvals(nden,2)-SUM(bndvals(nspc(1):nspc(Nspec-1),2)))*cp_in(Nspec)) / &
                        (SUM(bndvals(nspc(1):nspc(Nspec-1),2)/MW_in(1:Nspec-1))+(bndvals(nden,2)-SUM(bndvals(nspc(1):nspc(Nspec-1),2)))/MW_in(Nspec)) - 1.0_pr )
          END IF

          rhoYg(1) = (SUM(rhoYtop(1:Nspec-1)*gr_in(1:Nspec-1)) + (rho0top-SUM(rhoYtop(1:Nspec-1)))*gr_in(Nspec))
          rhoYg(2) = (SUM(rhoYbot(1:Nspec-1)*gr_in(1:Nspec-1)) + (rho0bot-SUM(rhoYbot(1:Nspec-1)))*gr_in(Nspec))
          drho0(1) = drho0top
          drho0(2) = drho0bot
          P0(1) = rho0top*Tconst*SUM(1.0_pr/MW_in(:)*Y0top(:))
          P0(2) = rho0bot*Tconst*SUM(1.0_pr/MW_in(:)*Y0bot(:))
          
          IF (splitFBpress) THEN
             CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, BIASING_BACKWARD+meth, 10, 1, 1, 1)
          ELSE
             CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 10, 1, 1, 1)
          END IF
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
          
          IF (splitFBpress) CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nlocal, BIASING_FORWARD+meth, 10, 1, 1, 1)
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

         IF (par_rank.EQ.0) THEN
          PRINT *, 'rhoYg', rhoYg
          PRINT *, 'dP0', dP0
          PRINT *, 'P0', P0
          PRINT *, 'drho0', drho0
          PRINT *, 'c0', c0
         END IF
     !^^^^^^^^^^^^^^^^^^^^^^^^^^^Zero Order Quantities^^^^^^^^^^^^^^^^^^^^^^^^^^^
  
       IF (tfacczn>0.0_pr) THEN
        IF (itfacczn<0.0_pr) THEN
          czn_min = xyzzone(1,1)
          czn_max = xyzzone(2,1)
          xyzzone(1,1) = -Lczn
          xyzzone(2,1) =  Lczn
          cczn = MINVAL(SQRT(gamm/MW_in*Tconst))
          tczn = MAXVAL(ABS(xyzlimits(:,1)))/cczn*tfacczn
         IF (par_rank.EQ.0) THEN
          PRINT *, '*****************************************************'
          PRINT *, 'APPLYING TEMPORARY COORD_ZONE'
          PRINT *, 'COORD_ZONE OUTSIDE OF x=[',-Lczn,',',Lczn,']'
          PRINT *, 'MINIMUM WAVE SPEED: ', cczn
          PRINT *, 'MAXIMUM DISTANCE: ', MAXVAL(ABS(xyzlimits(:,1)))
          PRINT *, 'TIME SAFETY FACTOR: ', tfacczn
          PRINT *, 'STOPPING TIME FOR COORD_ZONE: ', tczn
          PRINT *, '*****************************************************'
         END IF
          modczn = .TRUE.
        ELSE
          modczn = .FALSE.
          cczn = MINVAL(SQRT(gamm/MW_in*Tconst))
          itczn = Lczn/cczn*itfacczn
         IF (par_rank.EQ.0) THEN
          PRINT *, '*****************************************************'
          PRINT *, 'TEMPORARY COORD_ZONE WILL START LATER'
          PRINT *, 'COORD_ZONE OUTSIDE OF x=[',-Lczn,',',Lczn,']'
          PRINT *, 'MINIMUM WAVE SPEED: ', cczn
          PRINT *, 'MAXIMUM DISTANCE: ', MAXVAL(ABS(xyzlimits(:,1)))
          PRINT *, 'STARTING TIME SAFETY FACTOR: ', itfacczn
          PRINT *, 'STARTING TIME FOR COORD_ZONE: ', itczn
          PRINT *, '*****************************************************'
         END IF
        END IF  
       END IF

  IF (par_rank.EQ.0) WRITE( *,'( "in user_IC t_local, nwlt " , f30.20, 1x , i5.5 )' ) t_local , nlocal
  maxMa=0.0_pr

          Xtopg = (1.0_pr-layerthresh)*(1.0_pr-peakchange)+layerthresh*peakchange
          Xbotg = layerthresh*(1.0_pr-peakchange)+(1.0_pr-layerthresh)*peakchange
 
          Xdelta = 0.1_pr
           
          Xvals(:) = ( u(:,nden) - SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2) ) / MW_in(Nspec)
          DO i=1,Nspec-1
             Xvals(:) = Xvals(:) + u(:,nspc(i))/MW_in(i)
          END DO
          Xvals(:) = u(:,nspc(1))/MW_in(1)/Xvals(:)
          Xvals(:) = (Xvals(:)-Xtopg)/((Xvals(:)-Xtopg)**2 + Xdelta**2)
          CALL c_diff_fast(Xvals(:), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 11, 1, 1, 1) 
          zdiffs(:) =   du(1,:,1)**2 - 2.0_pr*Xvals(:)*d2u(1,:,1)
          DO i=1,nlocal
             IF (ABS(d2u(1,i,1)) .lt. 1.0e-12_pr) THEN
                IF (ABS(du(1,i,1)) .lt. 1.0e-12_pr) THEN
                   zdiffs(i) = -Lxyz(1)
                ELSE
                   zdiffs(i) = x(i,1)-Xvals(i)/du(1,i,1)
                END IF
             ELSEIF (zdiffs(i) .ge. 0.0_pr)  THEN
                IF (ABS(du(1,i,1)) .lt. 1.0e-12_pr) THEN
                   zdiffs(i) = -Lxyz(1)
                ELSE
                   zdiffsm(i) =  (-du(1,i,1)-SQRT(zdiffs(i)))/d2u(1,i,1) + Xvals(i)/du(1,i,1)
                   zdiffs(i)  =  (-du(1,i,1)+SQRT(zdiffs(i)))/d2u(1,i,1) + Xvals(i)/du(1,i,1)
                   IF (ABS(zdiffsm(i)) < ABS(zdiffs(i))) THEN
                      zdiffs(i) = zdiffsm(i)+x(i,1) - Xvals(i)/du(1,i,1)
                   ELSE
                      zdiffs(i) = zdiffs(i)+x(i,1) - Xvals(i)/du(1,i,1)
                   END IF
                END IF
             ELSE
                zdiffs(i) = -Lxyz(1)
             END IF
             IF (ABS(zdiffs(i)-x(i,1))>h_arr(1,i)) zdiffs(i) = -Lxyz(1)
          END DO          
          layertop = MAXVAL(zdiffs(:))
          CALL parallel_global_sum (REALMAXVAL=layertop)

          Xvals(:) = ( u(:,nden) - SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2) ) / MW_in(Nspec)
          DO i=1,Nspec-1
             Xvals(:) = Xvals(:) + u(:,nspc(i))/MW_in(i)
          END DO
          Xvals(:) = u(:,nspc(1))/MW_in(1)/Xvals(:)
          Xvals(:) = (Xvals(:)-Xbotg)/((Xvals(:)-Xbotg)**2 + Xdelta**2)
          CALL c_diff_fast(Xvals(:), du(1,:,:), d2u(1,:,:), j_lev, nlocal, meth, 11, 1, 1, 1) 
          zdiffs(:) =   du(1,:,1)**2 - 2.0_pr*Xvals(:)*d2u(1,:,1)
          DO i=1,nlocal
             IF (ABS(d2u(1,i,1)) .lt. 1.0e-12_pr) THEN
                IF (ABS(du(1,i,1)) .lt. 1.0e-12_pr) THEN
                   zdiffs(i) = Lxyz(1)
                ELSE
                   zdiffs(i) = x(i,1)-Xvals(i)/du(1,i,1)
                END IF
             ELSEIF (zdiffs(i) .ge. 0.0_pr)  THEN
                IF (ABS(du(1,i,1)) .lt. 1.0e-12_pr) THEN
                   zdiffs(i) = Lxyz(1)
                ELSE                
                   zdiffsm(i) =  (-du(1,i,1)-SQRT(zdiffs(i)))/d2u(1,i,1) + Xvals(i)/du(1,i,1)
                   zdiffs(i)  =  (-du(1,i,1)+SQRT(zdiffs(i)))/d2u(1,i,1) + Xvals(i)/du(1,i,1)
                   IF (ABS(zdiffsm(i)) < ABS(zdiffs(i))) THEN
                      zdiffs(i) = zdiffsm(i)+x(i,1) - Xvals(i)/du(1,i,1)
                   ELSE
                      zdiffs(i) = zdiffs(i)+x(i,1) - Xvals(i)/du(1,i,1)
                   END IF
                END IF
             ELSE
                zdiffs(i) = Lxyz(1)
             END IF
             IF (ABS(zdiffs(i)-x(i,1))>h_arr(1,i))  zdiffs(i) = Lxyz(1)
          END DO          
          layerbot = MINVAL(zdiffs(:))
          CALL parallel_global_sum (REALMINVAL=layerbot)

          layerwidth=layertop-layerbot
          mynwlt_global = nlocal
          CALL parallel_global_sum (INTEGER=mynwlt_global)
  END SUBROUTINE user_initial_conditions

  SUBROUTINE hydroP (hydP,nlocal,speci)
    !--Gives hydrostatic pressure with constant Temperature
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, speci
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: hydP
    INTEGER :: i,  minzloc
    REAL (pr) :: minzdiff, zdiff, pshift

        IF (hydropic) THEN
           IF (hydroln) THEN
              Ptop=MINVAL(hydP)
              CALL parallel_global_sum (REALMINVAL=Ptop)
              hydP=DLOG(hydP)
              curspec=speci
              CALL my_hydropressln(hydP,nlocal) ! ln(pressure)
              minzdiff=xyzlimits(2,1)-xyzlimits(1,1)
              minzloc=1
              DO i=1,nlocal
                 zdiff=x(i,1)
                 IF (ABS(zdiff) < minzdiff) THEN 
                    minzloc=i
                    minzdiff=ABS(zdiff)
                 END IF   
              END DO
              IF (shiftp) THEN
                 pshift=DLOG(Pint)-hydP(minzloc)  
                 IF (par_rank.EQ.0) THEN
                    PRINT *, 'SHIFTING LN[PRESSURE] AFTER LINSOLVE'
                    PRINT *, 'rank', par_rank, 'MINZDIFF=', minzdiff, ' MINZLOC=', minzloc
                    PRINT *, 'rank', par_rank, 'ln(p(minzloc))=', hydP(minzloc), ' lnpshift=', pshift
                 END IF
                 CALL valminzdiff(minzdiff,pshift)
                 IF (par_rank.EQ.0) THEN
                    PRINT *, 'SHIFTING LN[PRESSURE] AFTER LINSOLVE'
                    PRINT *, 'rank', par_rank, 'MINZDIFF=', minzdiff, ' MINZLOC=', minzloc
                    PRINT *, 'rank', par_rank, 'ln(p(minzloc))=', hydP(minzloc), ' lnpshift=', pshift
                    PRINT *, 'lnPtop=', Ptop
                 END IF
                 hydP=hydP+pshift
                 IF (par_rank.EQ.0) THEN
                    PRINT *, 'AFTER SHIFTING LN[PRESSURE]'
                    PRINT *, 'new ln(p(minzloc))', hydP(minzloc)
                 END IF
              END IF    
              hydP=DEXP(hydP)
              Ptop=MINVAL(hydP)
              CALL parallel_global_sum (REALMINVAL=Ptop)
           ELSE
              Ptop=MINVAL(hydP)
              CALL parallel_global_sum (REALMINVAL=Ptop)
              curspec=speci
              CALL my_hydropress(hydP,nlocal) ! pressure

              minzdiff=xyzlimits(2,1)-xyzlimits(1,1)
              minzloc=1
              DO i=1,nlocal
                 zdiff=x(i,1)
                 IF (ABS(zdiff) < minzdiff) THEN 
                    minzloc=i
                    minzdiff=ABS(zdiff)
                 END IF   
              END DO
              IF (shiftp) THEN
                 pshift=hydP(minzloc)/Pint 
                 CALL valminzdiff(minzdiff,pshift)
                 IF (par_rank.EQ.0) THEN
                    PRINT *, 'SHIFTING PRESSURE AFTER LINSOLVE'
                    PRINT *, 'MINZDIFF=', minzdiff, ' MINZLOC=', minzloc
                    PRINT *, 'p(minzloc)=', hydP(minzloc), ' pshift=', pshift
                    PRINT *, 'Ptop=', Ptop
                 END IF        
                 hydP=hydP/pshift
                 IF (par_rank.EQ.0) THEN
                    PRINT *, 'AFTER SHIFTING PRESSURE'
                    PRINT *, 'new p(minzloc)', hydP(minzloc)    
                 END IF
              END IF
              Ptop=MINVAL(hydP) 
              CALL parallel_global_sum (REALMINVAL=Ptop)
           END IF
        END IF
  END SUBROUTINE hydroP

  SUBROUTINE meanP (hydP,nlocal,ne_local)
    !--Gives hydrostatic pressure with constant Temperature
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (nlocal,ne_local), INTENT(INOUT) :: hydP
    INTEGER :: i
    REAL (pr), DIMENSION (nlocal,Nspec) :: baseP
    INTEGER, PARAMETER :: methdiff=1, IDdiff=01, meth=1
    DO i=1,Nspec
       baseP(:,i) = Pint*DEXP(-pureg(i)*x(:,1)/pureR(i)/Tconst)
       CALL hydroP(baseP(:,i),nlocal,i)
    END DO
    Amp = 0.0_pr
    CALL smoothX (hydP(:,nspc(1):nspc(Nspec-1)),nlocal,methdiff,IDdiff)
    hydP(:,nvel(1))=(hydP(:,nspc(1))-peakchange)/(1.0_pr-2.0_pr*peakchange)  !undo-ing the peakchange, to be used for discountinuous field solutions.
    CALL smoothpert (baseP(:,1),baseP(:,2),hydP(:,nprs),hydP(:,nvel(1)),nlocal,methdiff,IDdiff)  !p       
    hydP(:,nspc(1))=MW_in(1)*hydP(:,nspc(1))/(MW_in(1)*hydP(:,nspc(1))+MW_in(2)*(1.0_pr-hydP(:,nspc(1))))   !Y from X 
    DO i=1,Nspec-1
       baseP(:,i) = hydP(:,nspc(i))
    END DO
    baseP(:,Nspec) = 1.0_pr - SUM(baseP(:,1:Nspec-1),DIM=2)
    hydP(:,nden) = hydP(:,nspc(1))/MW_in(1)
    DO i=2,Nspec-1
       hydP(:,nden) = hydP(:,nden) + hydP(:,nspc(i))/MW_in(i)
    END DO
    hydP(:,nden) = hydP(:,nden) + (1.0_pr-SUM(hydP(:,nspc(1):nspc(Nspec-1)),DIM=2))/MW_in(Nspec)  !R
    hydP(:,nden) = hydP(:,nprs)/hydP(:,nden)/Tconst !rho

    hydP(:,nvel(1):nvel(dim)) = 0.0_pr
    !hydP(:,nspc(1)) = hydP(:,nden)*hydP(:,nspc(1))
    hydP(:,nspc(1):nspc(Nspec-1)) = 0.0_pr
    hydP(:,neng)    = hydP(:,nden)*baseP(:,1)*cp_in(1)*Tconst - hydP(:,nprs)
    DO i=2,Nspec
       hydP(:,neng) = hydP(:,neng) + hydP(:,nden)*baseP(:,i)*cp_in(i)*Tconst
    END DO
  END SUBROUTINE meanP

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

  SUBROUTINE smoothX (smoothu,nlocal,methdiff,IDdiff)
    !--Gives hydrostatic pressure with constant Temperature
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal,Nspec-1), INTENT(INOUT) :: smoothu
    INTEGER, INTENT(IN) :: methdiff, IDdiff
    REAL (pr) :: diffdt, difft, curt
    REAL (pr), DIMENSION (dim) :: delxyz
    REAL (pr), DIMENSION (Nspec-1,nlocal,dim) :: du
    REAL (pr), DIMENSION (Nspec-1,nlocal,dim) :: d2u
    INTEGER :: Nt, tstp
    REAL (pr) :: zdiff
    INTEGER :: i

        IF (stepic) THEN
           DO i=1,nlocal
              zdiff=(x(i,1) - Amp*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))) 
              IF (zdiff .gt. 1.0e-12_pr) THEN
                 smoothu(i,:)=1.0_pr-peakchange
              ELSEIF (zdiff .lt. -1.0e-12_pr) THEN
                 smoothu(i,:)=peakchange
              ELSE
                 smoothu(i,:)=0.5_pr
              END IF
           END DO
        ELSE IF (doicdiff) THEN
           DO i=1,nlocal
              zdiff=(x(i,1) - Amp*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))) 
              IF (zdiff .gt. 1.0e-12_pr) THEN
                 smoothu(i,:)=1.0_pr-peakchange
              ELSEIF (zdiff .lt. -1.0e-12_pr) THEN
                 smoothu(i,:)=peakchange
              ELSE
                 smoothu(i,:)=0.5_pr
              END IF
           END DO
           delxyz(:)=(xyzlimits(2,:)-xyzlimits(1,:))/REAL(mxyz(:)*2**(j_mx-1),pr)  !delxyz=L/N in every direction
           diffdt=Dfac/2.0_pr/(SUM(1.0_pr/delxyz(:)**2))
           difft=4.0_pr*alphcoef/(SUM(1.0_pr/delxyz(:)**2)) 
           Nt=CEILING(difft/diffdt)
           tstp=0
           curt=0.0_pr
           IF (par_rank.EQ.0) THEN
              PRINT *, '*******BEFORE INITIALIZATION DIFFUSION*******'
              IF (diffalldir) THEN
                 PRINT *, 'DIFFUSING IN ALL DIRECTIONS'
              ELSE
                 PRINT *, 'DIFFUSING ONLY IN THE X-DIRECTION'
              END IF
              WRITE(*,'("diff dt=",E12.5,"  stop t=",E12.5,"  Nt=",I5)') diffdt, difft, Nt
           END IF
           DO WHILE(curt.lt.difft)  
              curt=curt+diffdt
              tstp=tstp+1   
              CALL c_diff_fast(smoothu(:,1:Nspec-1), du(1:Nspec-1,:,:), d2u(1:Nspec-1,:,:), j_lev, nlocal, methdiff, IDdiff, Nspec-1, 1,Nspec-1)
              DO i=1,Nspec-1
                 IF (diffalldir) THEN
                    smoothu(:,i)=smoothu(:,i)+diffdt*SUM(d2u(i,:,:),DIM=2)
                 ELSE
                    smoothu(:,i)=smoothu(:,i)+diffdt*d2u(i,:,1)
                 END IF
              END DO
           END DO
           IF (par_rank.EQ.0) THEN
              PRINT *, '********AFTER INITIALIZATION DIFFUSION*******'
              WRITE(*,'("diff dt=",E12.5,"    stop t=",E12.5,"         Nt=",I5)') diffdt, difft, Nt
              WRITE(*,'("diff dt=",E12.5,"  actual t=",E12.5,"  actual Nt=",I5)') diffdt, curt, tstp
           END IF
        ELSE
           IF (useerf) THEN
              DO i=1,nlocal
                 zdiff=(x(i,1) - Amp*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))) 
                 smoothu(i,:) = 1.0_pr/2.0_pr +  (1.0_pr/2.0_pr - peakchange) * DERF(zdiff/icerfdelta)
              END DO
           ELSE
              DO i=1,nlocal
                 zdiff=(x(i,1) - Amp*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))) 
                 smoothu(i,:) = 1.0_pr/2.0_pr +  (1.0_pr/2.0_pr - peakchange) * DTANH(zdiff/ictanhdelta)
              END DO
           END IF
        END IF
  END SUBROUTINE smoothX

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
                 zdiff=(x(i,1) - Amp*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1))))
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
                 zdiff=(x(i,1) - Amp*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1))))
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
              IF (par_rank.EQ.0) THEN
                 PRINT *, '*******BEFORE INITIALIZATION DIFFUSION FOR PERTURBATION*******'
                 IF (pertdiffalldir) THEN
                    PRINT *, 'DIFFUSING IN ALL DIRECTIONS'
                 ELSE
                    PRINT *, 'DIFFUSING ONLY IN THE X-DIRECTION'
                 END IF
                 WRITE(*,'("diff dt=",E12.5,"  stop t=",E12.5,"  Nt=",I5)') diffdt, difft, Nt
              END IF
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
              IF (par_rank.EQ.0) THEN
                 PRINT *, '********AFTER INITIALIZATION DIFFUSION FOR PERTURBATION*******'
                 WRITE(*,'("diff dt=",E12.5,"    stop t=",E12.5,"         Nt=",I5)') diffdt, difft, Nt
                 WRITE(*,'("diff dt=",E12.5,"  actual t=",E12.5,"  actual Nt=",I5)') diffdt, curt, tstp
              END IF
           ELSE 
              DO i=1,nlocal
                 zdiff=(x(i,1) - Amp*PRODUCT(DCOS(x(i,2:dim)*lams(1:dim-1)))) 
                 IF (pertuseerf) THEN
                    smoothu(i) = ( (1.0_pr+ DERF(zdiff/ icerfdelta))*u1(i) + (1.0_pr- DERF(zdiff/ icerfdelta))*u2(i) )*0.5_pr
                 ELSE
                    smoothu(i) = ( (1.0_pr+DTANH(zdiff/ictanhdelta))*u1(i) + (1.0_pr-DTANH(zdiff/ictanhdelta))*u2(i) )*0.5_pr
                 END IF
              END DO
           END IF
  END SUBROUTINE smoothpert

  SUBROUTINE smoothp (u1,u2,smoothu,nlocal)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(IN) :: u1,u2
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: smoothu
    REAL (pr) :: zdiff
    INTEGER :: i

    DO i=1,nlocal
       zdiff=x(i,1) 
       IF (pertuseerf) THEN
          smoothu(i) = ( (1.0_pr+ DERF(zdiff/ icerfdelta))*u1(i) + (1.0_pr- DERF(zdiff/ icerfdelta))*u2(i) )*0.5_pr
       ELSE
          smoothu(i) = ( (1.0_pr+DTANH(zdiff/ictanhdelta))*u1(i) + (1.0_pr-DTANH(zdiff/ictanhdelta))*u2(i) )*0.5_pr
       END IF
    END DO
  END SUBROUTINE smoothp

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

  SUBROUTINE my_hydropress (myp,nlocal)
    !--Gives hydrostatic pressure with constant Temperature
    IMPLICIT NONE
    INTEGER, PARAMETER :: ne_local = 1
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT(INOUT) :: myp
    REAL (pr), DIMENSION (nlocal,ne_local) :: f
    REAL (pr), DIMENSION (ne_local) :: scl_p
    INTEGER, DIMENSION(ne_local) :: clip
    INTEGER :: i, mymeth
    IF (Linsdu == 1) THEN
       f = myrhs_hydropress_du(nlocal,ne_local,j_lev)
    ELSE IF (Linsdu == 2) THEN
       f = myrhs_hydropress(nlocal,ne_local,j_lev)
    ELSE IF (Linsdu == 3) THEN
       IF (hydrofull) curspec = 0
       f = myrhs_hydropress_FB(nlocal,ne_local,j_lev)
    ELSE
       f = myrhs_hydropress_d2u(nlocal,ne_local,j_lev)
    END IF
    clip = 0
    mymeth = 1
    scl_p = Pint

    IF (useLins) THEN
       IF (par_rank.EQ.0) PRINT *, 'In my_hydropress, calling Linsolve.........'
       IF (Linsdu == 1) THEN
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropress_du, myLu_diag_hydropress_du, SCL=scl_p) !with scaling
       ELSE IF (Linsdu == 2) THEN
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropress, myLu_diag_hydropress, SCL=scl_p) !with scaling
       ELSE IF (Linsdu == 3) THEN
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropress_FB, myLu_diag_hydropress_FB, SCL=scl_p) !with scaling
       ELSE
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropress_d2u, myLu_diag_hydropress_d2u, SCL=scl_p) !with scaling
       END IF
       IF (par_rank.EQ.0) PRINT *, 'In my_hydropress, ......................... Linsolved'
    ELSE
       IF (par_rank.EQ.0) PRINT *, 'In my_hydropress, calling gmres.........'
       CALL gmres (j_lev, mykry, nlocal, ne_local, mymeth, clip, myp, f, myLu_hydropress, myLu_diag_hydropress)
!       CALL BiCGSTAB (j_lev, nlocal, ne_local, mylen, mymeth, clip, mytol, myp, f, myLu_hydropress, myLu_diag_hydropress) !without scaling
!       CALL Jacoby (myp, f, j_lev, nlocal, ne_local,mylen, mymeth, clip, myLu_hydropress, myLu_diag_hydropress) !without scaling
       IF (par_rank.EQ.0) PRINT *, 'In my_hydropress, ...................... gmresed'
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
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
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

    IF (hydrofull) CALL shiftindices(globalY, localY, jlev, nlocal, ne_local)
    CALL c_diff_fast (myu(1:nlocal), du(1,:,:), d2u(1,:,:), jlev, nlocal, methuse1, 10, 1, 1, 1)

    IF (hydrofull) THEN
       DO ii=1,nlocal
          myr = (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          localY(ii,1) = du(1,ii,1) + myg/Tconst/myr*myu(ii)   !du/dx+g/R/T0/Fr^2 * u
       END DO
    ELSE
       localY(1:nlocal,1) = du(1,1:nlocal,1) + pureg(curspec)/Tconst/pureR(curspec)*myu(1:nlocal)
    END IF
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
             ELSE IF (face(1) == -1) THEN
                myLu_hydropress(iloc(1:nloc)) = localY(iloc(1:nloc),1)  !Neumann conditions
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
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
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

    IF (hydrofull) CALL shiftindices(globalY, localY, jlev, nlocal, ne_local)
    CALL c_diff_diag ( dub_diag, d2u_diag, jlev, nlocal, methuse2, methuse1, 10)
    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, methuse1, methuse2, -11)

    IF (hydrofull) THEN
       DO ii=1,nlocal
          myr = (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          localY(ii,1) = myg/Tconst/myr   !du/dx+g/R/T0/Fr^2 * u
       END DO
    ELSE
       localY(1:nlocal,1) = pureg(curspec)/Tconst/pureR(curspec)
    END IF

    myLu_diag_hydropress(1:nlocal) = d2u_diag(1:nlocal,1) + dub_diag(1:nlocal,1)*localY(1:nlocal,1)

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
             ELSE IF (face(1) == -1) THEN
                myLu_diag_hydropress(iloc(1:nloc)) = du_diag(iloc(1:nloc),1) + localY(iloc(1:nloc),1) !Neumann conditions
             END IF 
          END IF
       END IF
    END DO
  END FUNCTION myLu_diag_hydropress

  FUNCTION myrhs_hydropress(nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropress
    INTEGER :: i, ii, idim
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    myrhs_hydropress(1:nlocal,1) = 0.0_pr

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
                myrhs_hydropress(iloc(1:nloc),1) = Ptop  !Dirichlet conditions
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
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
    REAL (pr) :: myg, myr

    methc = meth_in

    IF (hydrofull) CALL shiftindices(globalY, localY, jlev, nlocal, ne_local)
    CALL c_diff_fast (myu(1:nlocal), du(1,:,:), d2u(1,:,:), jlev, nlocal, methc, 11, 1, 1, 1)

    IF (hydrofull) THEN
       DO ii=1,nlocal
          myr = (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          localY(ii,1) = myg/Tconst/myr  
       END DO
    ELSE
       localY(:,1) = pureg(curspec)/Tconst/pureR(curspec)  
    END IF
    myLu_hydropress_d2u(1:nlocal) = d2u(1,:,1) + du(1,:,1)*localY(:,1)  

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
             ELSE IF (face(1) == -1) THEN
                myLu_hydropress_d2u(iloc(1:nloc)) = du(1,iloc(1:nloc),1) + myu(iloc(1:nloc))*localY(iloc(1:nloc),1)  !Neumann conditions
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
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
    REAL (pr) :: myg, myr

    methc = meth_in

    IF (hydrofull) CALL shiftindices(globalY, localY, jlev, nlocal, ne_local)

    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, methc, methc, 11)
    IF (hydrofull) THEN
       DO ii=1,nlocal
          myr = (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          localY(ii,1) = myg/Tconst/myr  
       END DO
    ELSE
       localY(:,1) = pureg(curspec)/Tconst/pureR(curspec)  
    END IF
    myLu_diag_hydropress_d2u(1:nlocal) = d2u_diag(1:nlocal,1) + du_diag(1:nlocal,1)*localY(1:nlocal,1)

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
             ELSE IF (face(1) == -1) THEN
                myLu_diag_hydropress_d2u(iloc(1:nloc)) = du_diag(iloc(1:nloc),1) + localY(iloc(1:nloc),1)  !Neumann conditions
             END IF 
          END IF
       END IF
    END DO
  END FUNCTION myLu_diag_hydropress_d2u

  FUNCTION myrhs_hydropress_d2u(nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropress_d2u
    INTEGER :: i, ii, idim
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    myrhs_hydropress_d2u(1:nlocal,1) = 0.0_pr
       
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
                   myrhs_hydropress_d2u(iloc(i),1) = Ptop !Dirichlet conditions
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

    INTEGER :: i, ii, meth, methc, methf, methb, methuse, idim
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
    REAL (pr) :: myg, myr

    IF (hydrofull) CALL shiftindices(globalY, localY, jlev, nlocal, ne_local)
    IF (hydrofull) THEN
       DO ii=1,nlocal
          myr = (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          localY(ii,1) = myg/Tconst/myr  
       END DO
    ELSE
       localY(:,1) = pureg(curspec)/Tconst/pureR(curspec)  
    END IF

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

       myLu_hydropress_du(1:nlocal) = du(1,1:nlocal,1) + localY(1:nlocal,1)*myu(1:nlocal) !du/dx+g/R/T0/Fr^2 * u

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
                myLu_hydropress_du(iloc(1:nloc)) = myu(iloc(1:nloc))  !Dirichlet conditions
             END IF
          END IF
       END DO
  END FUNCTION myLu_hydropress_du

  FUNCTION myLu_diag_hydropress_du (jlev,  nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_diag_hydropress_du

    INTEGER :: i, ii, methc, methf, methb, methuse
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
    REAL (pr) :: myg, myr

    IF (hydrofull) CALL shiftindices(globalY, localY, jlev, nlocal, ne_local)
    IF (hydrofull) THEN
       DO ii=1,nlocal
          myr = (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          localY(ii,1) = myg/Tconst/myr  
       END DO
    ELSE
       localY(:,1) = pureg(curspec)/Tconst/pureR(curspec)  
    END IF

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
    
       myLu_diag_hydropress_du(1:nlocal) = du_diag(1:nlocal,1) + localY(1:nlocal,1)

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
                myLu_diag_hydropress_du(iloc(1:nloc)) = 1.0_pr   !Dirichlet conditions
             END IF
          END IF
       END DO
  END FUNCTION myLu_diag_hydropress_du

  FUNCTION myrhs_hydropress_du(nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropress_du
    INTEGER :: i, ii, idim
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

       myrhs_hydropress_du(1:nlocal,1) = 0.0_pr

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
                   myrhs_hydropress_du(iloc(i),1) = Ptop  !Dirichlet conditions
                END DO
             END IF
          END IF
       END DO
  END FUNCTION myrhs_hydropress_du

  FUNCTION myLu_hydropress_FB (jlev, myu, nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local), INTENT (INOUT) :: myu
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_hydropress_FB

    INTEGER :: i, ii, meth, methc, methf, methb, methuse, idim
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
    REAL (pr) :: myg, myr

    IF (hydrofull) CALL shiftindices(globalY, localY, jlev, nlocal, ne_local)
    IF (hydrofull) THEN
       DO ii=1,nlocal
          myr = (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          localY(ii,1) = myg/Tconst/myr  
       END DO
    ELSE
       localY(:,1) = pureg(curspec)/Tconst/pureR(curspec)  
    END IF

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
    CALL c_diff_fast (myu, du, d2u, jlev, nlocal, methb, 10, ne_local, 1, ne_local)
    myLu_hydropress_FB(1:nlocal) = du(1,1:nlocal,1) 
    CALL c_diff_fast (myu, du, d2u, jlev, nlocal, methf, 10, ne_local, 1, ne_local)
    !CALL smoothX(d2u(1,:,1),nlocal,1,01)
    !d2u(1,:,1)=(d2u(1,:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  
    d2u(1,:,1) = 0.0_pr
    DO i=1,nlocal
       IF (x(i,1) .gt. 0.0_pr) d2u(1,i,1) = 1.0_pr
    END DO
    myLu_hydropress_FB(1:nlocal) = myLu_hydropress_FB(1:nlocal)*d2u(1,1:nlocal,1) + du(1,1:nlocal,1)*(1.0_pr-d2u(1,1:nlocal,1)) + localY(1:nlocal,1)*myu(1:nlocal) 

    DO i=1,nlocal
       IF (ABS(x(i,1)) .lt. 1.0e-12) myLu_hydropress_FB(i) = myu(i)
       IF (cuttop .AND. curspec == 1 .AND. (x(i,1) .lt. cuttopat)) myLu_hydropress_FB(i) = myu(i)
       IF (cutbot .AND. curspec == 2 .AND. (x(i,1) .gt. cutbotat)) myLu_hydropress_FB(i) = myu(i)
    END DO
  END FUNCTION myLu_hydropress_FB

  FUNCTION myLu_diag_hydropress_FB (jlev,  nlocal, ne_local, meth_in)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jlev, nlocal, ne_local, meth_in
    REAL (pr), DIMENSION (nlocal*ne_local) :: myLu_diag_hydropress_FB

    INTEGER :: i, ii, methc, methf, methb, methuse
    REAL (pr), DIMENSION (nlocal,dim) :: du_diag, d2u_diag
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
    REAL (pr) :: myg, myr

    IF (hydrofull) CALL shiftindices(globalY, localY, jlev, nlocal, ne_local)
    IF (hydrofull) THEN
       DO ii=1,nlocal
          myr = (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          localY(ii,1) = myg/Tconst/myr  
       END DO
    ELSE
       localY(:,1) = pureg(curspec)/Tconst/pureR(curspec)  
    END IF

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

    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, methb, methb, 10)
    myLu_diag_hydropress_FB(1:nlocal) = du_diag(1:nlocal,1) 
    CALL c_diff_diag ( du_diag, d2u_diag, jlev, nlocal, methf, methf, 10)
    !CALL smoothX(d2u_diag(:,1),nlocal,1,01)
    !d2u_diag(:,1)=(d2u_diag(:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  
    d2u_diag(:,1) = 0.0_pr
    DO i=1,nlocal
       IF (x(i,1) .gt. 0.0_pr) d2u_diag(i,1) = 1.0_pr
    END DO
    myLu_diag_hydropress_FB(1:nlocal) = myLu_diag_hydropress_FB(1:nlocal)*d2u_diag(1:nlocal,1) + du_diag(1:nlocal,1)*(1.0_pr-d2u_diag(1:nlocal,1)) + localY(1:nlocal,1) 

    DO i=1,nlocal
       IF (ABS(x(i,1)) .lt. 1.0e-12) myLu_diag_hydropress_FB(i) = 1.0_pr
       IF (cuttop .AND. curspec == 1 .AND. (x(i,1) .lt. cuttopat)) myLu_diag_hydropress_FB(i) = 1.0_pr
       IF (cutbot .AND. curspec == 2 .AND. (x(i,1) .gt. cutbotat)) myLu_diag_hydropress_FB(i) = 1.0_pr
    END DO
  END FUNCTION myLu_diag_hydropress_FB

  FUNCTION myrhs_hydropress_FB(nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropress_FB
    INTEGER :: i, ii, idim
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
    REAL (pr) :: myg, myr

    IF (hydrofull) CALL shiftindices(globalY, localY, jlev, nlocal, ne_local)
    IF (hydrofull) THEN
       DO ii=1,nlocal
          myr = (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          localY(ii,1) = myg/Tconst/myr  
       END DO
    ELSE
       localY(:,1) = pureg(curspec)/Tconst/pureR(curspec)  
    END IF

    myrhs_hydropress_FB(1:nlocal,1) = 0.0_pr

    DO i=1,nlocal
       IF (ABS(x(i,1)) .lt. 1.0e-12) myrhs_hydropress_FB(i,1) = Pint
       IF (cuttop .AND. curspec == 1 .AND. (x(i,1) .lt. cuttopat)) myrhs_hydropress_FB(i,1) = Pint*EXP(-pureg(curspec)/Tconst/pureR(curspec)*cuttopat)
       IF (cutbot .AND. curspec == 2 .AND. (x(i,1) .gt. cutbotat)) myrhs_hydropress_FB(i,1) = Pint*EXP(-pureg(curspec)/Tconst/pureR(curspec)*cutbotat)
    END DO
  END FUNCTION myrhs_hydropress_FB

  SUBROUTINE my_hydropressln (myp,nlocal)
    !--Gives hydrostatic ln[pressure] with constant Temperature
    IMPLICIT NONE
    INTEGER, PARAMETER :: ne_local = 1
    INTEGER, INTENT (IN) :: nlocal
    REAL (pr), DIMENSION (nlocal), INTENT(INOUT) :: myp
    REAL (pr), DIMENSION (nlocal,ne_local) :: f
    INTEGER, DIMENSION(ne_local) :: clip
    INTEGER :: i, mymeth

    IF (Linsdu == 1) THEN
       f = myrhs_hydropressln_du(nlocal,ne_local,j_lev)
    ELSE IF (Linsdu == 2) THEN
       f = myrhs_hydropressln(nlocal,ne_local,j_lev)
    ELSE
       f = myrhs_hydropressln_d2u(nlocal,ne_local,j_lev)
    END IF
    clip = 0
    mymeth = HIGH_ORDER

    IF (useLins) THEN
       IF (par_rank.EQ.0) PRINT *, 'In my_hydropressln, calling Linsolve.........'
       IF (Linsdu == 1) THEN
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropressln_du, myLu_diag_hydropressln_du) !without scaling
       ELSE IF (Linsdu == 2) THEN
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropressln, myLu_diag_hydropressln) !without scaling
       ELSE
          CALL Linsolve (myp, f , mytol, nlocal, ne_local, clip, myLu_hydropressln_d2u, myLu_diag_hydropressln_d2u) !without scaling
       END IF
       IF (par_rank.EQ.0) PRINT *, 'In my_hydropressln, ......................... Linsolved'
    ELSE
       IF (par_rank.EQ.0) PRINT *, 'In my_hydropressln, calling gmres.........'
       CALL gmres (j_lev, mykry, nlocal, ne_local, mymeth, clip, myp, f, myLu_hydropressln, myLu_diag_hydropressln)
!       CALL BiCGSTAB (j_lev, nlocal, ne_local, mylen, mymeth, clip, mytol, myp, f, myLu_hydropressln, myLu_diag_hydropressln) !without scaling
!       CALL Jacoby (myp, f, j_lev, nlocal, ne_local,mylen, mymeth, clip, myLu_hydropressln, myLu_diag_hydropressln) !without scaling
       IF (par_rank.EQ.0) PRINT *, 'In my_hydropressln, ...................... gmresed'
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

  FUNCTION myrhs_hydropressln(nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropressln
    INTEGER :: i, ii, idim, methc, methf, methb, methuse1, methuse2
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
    REAL (pr) :: myg, myr

    IF (hydrofull) CALL shiftindices(globalY, localY, jlev, nlocal, ne_local)
    IF (hydrofull) THEN
       DO ii=1,nlocal
          myr = (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          localY(ii,1) = myg/Tconst/myr  
       END DO
    ELSE
       localY(:,1) = pureg(curspec)/Tconst/pureR(curspec)  
    END IF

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

    myrhs_hydropressln(1:nlocal,1) = -localY(1:nlocal,1)  !rhs = -g/(R T_0)
    CALL c_diff_fast (myrhs_hydropressln(1:nlocal,1), du(1,:,:), d2u(1,:,:), jlev, nlocal, methuse2, 10, 1, 1, 1)
    myrhs_hydropressln(1:nlocal,1) = du(1,:,1)
   
    !--Boundary points
    du(1,1:nlocal,1) = -localY(1:nlocal,1)  !rhs = -g/(R T_0)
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
                   myrhs_hydropressln(iloc(i),1) = DLOG(Ptop) !Dirichlet conditions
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

  FUNCTION myrhs_hydropressln_d2u(nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropressln_d2u
    INTEGER :: i, ii, idim, methc
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: du
    REAL (pr), DIMENSION (ne_local,nlocal,dim) :: d2u
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
    REAL (pr) :: myg, myr

    IF (hydrofull) CALL shiftindices(globalY, localY, jlev, nlocal, ne_local)
    IF (hydrofull) THEN
       DO ii=1,nlocal
          myr = (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          localY(ii,1) = myg/Tconst/myr  
       END DO
    ELSE
       localY(:,1) = pureg(curspec)/Tconst/pureR(curspec)  
    END IF

    methc = 1

    myrhs_hydropressln_d2u(1:nlocal,1) = -localY(1:nlocal,1)  !rhs = -g/(R T_0)
    CALL c_diff_fast (myrhs_hydropressln_d2u(1:nlocal,1), du(1,:,:), d2u(1,:,:), jlev, nlocal, methc, 10, 1, 1, 1)
    myrhs_hydropressln_d2u(1:nlocal,1) = du(1,:,1)
   
    !--Boundary points
    du(1,1:nlocal,1) = -localY(1:nlocal,1)  !rhs = -g/(R T_0)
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
                   myrhs_hydropressln_d2u(iloc(i),1) = DLOG(Ptop)  !Dirichlet conditions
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

  FUNCTION myrhs_hydropressln_du(nlocal, ne_local,jlev)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ne_local, jlev
    REAL (pr), DIMENSION (nlocal,ne_local) :: myrhs_hydropressln_du
    INTEGER :: i, ii, idim
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc
    REAL (pr), DIMENSION (nlocal,1:Nspec-1) :: localY
    REAL (pr) :: myg, myr

    IF (hydrofull) CALL shiftindices(globalY, localY, jlev, nlocal, ne_local)
    IF (hydrofull) THEN
       DO ii=1,nlocal
          myr = (1.0_pr-SUM(localY(ii,:)))/MW_in(Nspec)  !R
          myg = (1.0_pr-SUM(localY(ii,:)))*gr_in(Nspec)  !g in x-direction
          DO i=1,Nspec-1
             myr = myr + localY(ii,i)/MW_in(i)
             myg = myg + gr_in(i)*localY(ii,i)
          END DO
          localY(ii,1) = myg/Tconst/myr  
       END DO
    ELSE
       localY(:,1) = pureg(curspec)/Tconst/pureR(curspec)  
    END IF

       myrhs_hydropressln_du(1:nlocal,1) = -localY(1:nlocal,1) !rhs = -g/(R T_0)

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
                   myrhs_hydropressln_du(iloc(i),1) = DLOG(Ptop)  !Dirichlet conditions
                END DO
             END IF
          END IF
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
                 IF (BCver == -100) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   END IF
                 ELSE IF (BCver == 1) THEN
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
                 ELSE IF (BCver == 11) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*e0top  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*Y0top(ie-nspc(1)+1)  !Dirichlet conditions
                   END IF
                 ELSE IF (BCver == 12) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   END IF
                 ELSE IF (BCver == 13) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie == nden) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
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
                 IF (BCver == -100) THEN
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   END IF
                 ELSE IF (BCver == 1) THEN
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
                 ELSE IF (BCver == 11) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*e0bot  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc)) - u(denshift+iloc(1:nloc))*Y0bot(ie-nspc(1)+1)  !Dirichlet conditions
                   END IF
                 ELSE IF (BCver == 12) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   END IF
                 ELSE IF (BCver == 13) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
                   ELSE IF(ie == nden) THEN
                      Lu(shift+iloc(1:nloc)) = u(shift+iloc(1:nloc))  !Dirichlet conditions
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
                 IF (BCver == -100) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                 ELSE IF (BCver == 1) THEN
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
                 ELSE IF (BCver == 11) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                 ELSE IF (BCver == 12) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                 ELSE IF (BCver == 13) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == nden) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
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
                 IF (BCver == -100) THEN
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                 ELSE IF (BCver == 1) THEN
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
                 ELSE IF (BCver == 11) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                 ELSE IF (BCver == 12) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   END IF
                 ELSE IF (BCver == 13) THEN 
                   IF(ie == nvel(1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == neng) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
                   ELSE IF(ie == nden) THEN
                      Lu_diag(shift+iloc(1:nloc)) = 1.0_pr  !Dirichlet conditions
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
                 IF (BCver == -100) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                 ELSE IF (BCver == 1) THEN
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
                 ELSE IF (BCver == 11) THEN 
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   END IF
                 ELSE IF (BCver == 12) THEN 
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   END IF
                 ELSE IF (BCver == 13) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = rhoetop 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = rhoYtop(ie+1-nspc(1))
                   ELSE IF(ie == nden) THEN
                      rhs(shift+iloc(1:nloc)) = rho0top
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
                 IF (BCver == -100) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   END IF
                 ELSE IF (BCver == 1) THEN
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
                 ELSE IF (BCver == 11) THEN 
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   END IF
                 ELSE IF (BCver == 12) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr
                   END IF
                 ELSE IF (BCver == 13) THEN
                   IF(ie == nvel(1)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie >= nvel(2) .AND. ie <= nvel(dim)) THEN
                      rhs(shift+iloc(1:nloc)) = 0.0_pr 
                   ELSE IF(ie == neng) THEN
                      rhs(shift+iloc(1:nloc)) = rhoebot 
                   ELSE IF(ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
                      rhs(shift+iloc(1:nloc)) = rhoYbot(ie+1-nspc(1))
                   ELSE IF(ie == nden) THEN
                      rhs(shift+iloc(1:nloc)) = rho0bot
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

  SUBROUTINE user_evolutionary_LODIslip_BC_rhs (myrhs_loc, myu_loc, myne_loc, mynloc, myjl, mymeth)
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
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: charX
    REAL (pr) :: cp, R, curY
    INTEGER :: l, nstp

    IF (ALLOCATED(temprhs_loc)) DEALLOCATE(temprhs_loc)
    ALLOCATE(temprhs_loc(myne_loc*mynloc))
    CALL internal_rhs(temprhs_loc,myu_loc,1,0)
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
    ALLOCATE(pres(mynloc,2),dmyu_loc(2,mynloc,dim),d2myu_loc(2,mynloc,dim))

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
    pres(:,2) = myu_loc(:,nvel(1))/myu_loc(:,nden)

    CALL c_diff_fast(pres(:,2), dmyu_loc(2,:,:), d2myu_loc(2,:,:), myjl, mynloc, mymeth, 10, 1, 1, 1) 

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
                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                ALLOCATE(charX(nloc,2))

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc(iloc(1:nloc),nden) !Y_Nspec
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)*cp_in(l)  !cp
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)/MW_in(l)  !R
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma=cp/(cp-R)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)/myu_loc(iloc(1:nloc),nden))  !c=SQRT(gamma*P/rho)
                
                charX(1:nloc,1) = myu_loc(iloc(1:nloc),nden)*dmyu_loc(2,iloc(1:nloc),1)
                charX(1:nloc,2) = charX(1:nloc,1)*d2myu_loc(1,iloc(1:nloc),2)**2

                myrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = myrhs_loc((nden-1)*mynloc+iloc(1:nloc)) - charX(1:nloc,1)
                DO ii=nvel(1),nvel(dim)
                   myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) - myu_loc(iloc(1:nloc),ii)/myu_loc(iloc(1:nloc),nden)*charX(1:nloc,1)
                END DO
                myrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = myrhs_loc((neng-1)*mynloc+iloc(1:nloc)) - &
                                                          0.5_pr*SUM(myu_loc(iloc(1:nloc),nvel(1):nvel(dim))**2,DIM=2)/myu_loc(iloc(1:nloc),nden)**2*charX(1:nloc,1) - &
                                                          1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr)*charX(1:nloc,2) 
                DO ii=nspc(1),nspc(Nspec-1)
                   myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = myrhs_loc((ii-1)*mynloc+iloc(1:nloc)) - myu_loc(iloc(1:nloc),ii)/myu_loc(iloc(1:nloc),nden)*charX(1:nloc,1)
                END DO

                IF (ALLOCATED(charX)) DEALLOCATE(charX) 
             END IF
          END IF
       END IF
    END DO
    IF (ALLOCATED(pres)) DEALLOCATE(pres) 
    IF (ALLOCATED(dmyu_loc)) DEALLOCATE(dmyu_loc) 
    IF (ALLOCATED(d2myu_loc)) DEALLOCATE(d2myu_loc) 
  END SUBROUTINE user_evolutionary_LODIslip_BC_rhs 

  SUBROUTINE user_evolutionary_LODIslip_BC_Drhs (Dmyrhs_loc, myu_loc, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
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
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: pres  !p0, p', u0, u'
    REAL (pr), DIMENSION (:,:,:), ALLOCATABLE :: dmyu_loc, d2myu_loc
    REAL (pr), DIMENSION (:,:),   ALLOCATABLE :: charX, charX_prev
    
    REAL (pr) :: cp, R, curY, cp_prev, R_prev, curY_prev
    INTEGER :: l, nstp

    IF (ALLOCATED(tempDrhs_loc)) DEALLOCATE(tempDrhs_loc)
    ALLOCATE(tempDrhs_loc(myne_loc*mynloc))
    CALL internal_Drhs(tempDrhs_loc,myu_loc,myu_loc_prev,mymeth,1,0)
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
    IF (ALLOCATED(dmyu_loc)) DEALLOCATE(dmyu_loc) 
    IF (ALLOCATED(d2myu_loc)) DEALLOCATE(d2myu_loc) 
    ALLOCATE(pres(mynloc,4),dmyu_loc(2,mynloc,dim),d2myu_loc(2,mynloc,dim))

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
       pres(nstp,1) = (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))/(cp_prev/R_prev-1.0_pr)  !pressure
       pres(nstp,2) = ( (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))*(cp_prev*R-cp*R_prev)/(cp_prev-R_prev)**2 +  &
                (myu_loc(nstp,neng)+0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden)**2*myu_loc(nstp,nden) -  &
                 SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))*myu_loc(nstp,nvel(1):nvel(dim)))/myu_loc_prev(nstp,nden) ) /  &
                (cp_prev/R_prev-1.0_pr) )
    END DO
    pres(:,3) = myu_loc_prev(:,nvel(1))/myu_loc_prev(:,nden)  !u0
    pres(:,4) = (myu_loc(:,nvel(1)) - myu_loc_prev(:,nvel(1))*myu_loc(:,nden)/myu_loc_prev(:,nden) )/myu_loc_prev(:,nden) !u'
 
    CALL c_diff_fast(pres(:,3:4), dmyu_loc(1:2,:,:), d2myu_loc(1:2,:,:), myjl, mynloc, mymeth, 10, 2, 1, 2) 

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
                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                IF (ALLOCATED(charX_prev)) DEALLOCATE(charX_prev)
                ALLOCATE(charX(nloc,2),charX_prev(nloc,2))

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0) 

                dmyu_loc(2,iloc(1:nloc),2) = (-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2) - &
                                                         (myu_loc_prev(iloc(1:nloc),nden)-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)) & 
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
                dmyu_loc(2,iloc(1:nloc),2) = 0.5_pr/DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)) * &
                        (d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),2)+dmyu_loc(1,iloc(1:nloc),2)*pres(iloc(1:nloc),1))/myu_loc_prev(iloc(1:nloc),nden) - &
                        d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)**2*myu_loc(iloc(1:nloc),nden)  !c'=1/2/SQRT(gamma0*P0/rho0)*(gamma*P/rho)'

                charX_prev(1:nloc,1) = myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),1)
                charX_prev(1:nloc,2) = charX_prev(1:nloc,1)*d2myu_loc(1,iloc(1:nloc),2)**2

                charX(1:nloc,1) = myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(2,iloc(1:nloc),1) + myu_loc(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),1) 
                charX(1:nloc,2) = charX(1:nloc,1)*d2myu_loc(1,iloc(1:nloc),2)**2 + charX_prev(1:nloc,1)*2.0_pr*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),2)

                Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) - charX(1:nloc,1)
                DO ii=nvel(1),nvel(dim)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) - myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,1) &
                     - (myu_loc(iloc(1:nloc),ii)-myu_loc_prev(iloc(1:nloc),ii)*myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden) )/myu_loc_prev(iloc(1:nloc),nden)*charX_prev(1:nloc,1)
                   Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) &
                      - 0.5_pr*myu_loc_prev(iloc(1:nloc),ii)**2/myu_loc_prev(iloc(1:nloc),nden)**2*charX(1:nloc,1) - myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)**2 * &
                                (myu_loc(iloc(1:nloc),ii)-myu_loc_prev(iloc(1:nloc),ii)*myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden))*charX_prev(1:nloc,1) 
                END DO
                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) - 1.0_pr/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr) * &
                              (charX(1:nloc,2) - dmyu_loc(1,iloc(1:nloc),2)/(d2myu_loc(1,iloc(1:nloc),1)-1.0_pr)*charX_prev(1:nloc,2)) 
                DO ii=nspc(1),nspc(Nspec-1)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) - myu_loc_prev(iloc(1:nloc),ii)/myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,1) &
                     - (myu_loc(iloc(1:nloc),ii)-myu_loc_prev(iloc(1:nloc),ii)*myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden) )/myu_loc_prev(iloc(1:nloc),nden)*charX_prev(1:nloc,1)
                END DO

                IF (ALLOCATED(charX)) DEALLOCATE(charX)
                IF (ALLOCATED(charX_prev)) DEALLOCATE(charX_prev)
             END IF
          END IF
       END IF
    END DO

    IF (ALLOCATED(pres)) DEALLOCATE(pres) 
    IF (ALLOCATED(dmyu_loc)) DEALLOCATE(dmyu_loc) 
    IF (ALLOCATED(d2myu_loc)) DEALLOCATE(d2myu_loc) 
  END SUBROUTINE user_evolutionary_LODIslip_BC_Drhs 

  SUBROUTINE user_evolutionary_LODIslip_BC_Drhs_diag (Drhs_diag_local, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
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
    REAL (pr), DIMENSION (mynloc,dim) :: du_diag_local, d2u_diag_local
    REAL (pr), DIMENSION (mynloc):: pres_prev
    REAL (pr), DIMENSION (mynloc,dim) :: dmyu_loc, d2myu_loc
    REAL (pr) :: cp_prev, R_prev, curY_prev
    INTEGER :: l, nstp

    IF (ALLOCATED(tempdiag_loc)) DEALLOCATE(tempdiag_loc)
    ALLOCATE(tempdiag_loc(myne_loc*mynloc))
    CALL internal_Drhs_diag(tempdiag_loc,myu_loc_prev,mymeth,1,0)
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

    pres_prev(:) = myu_loc_prev(:,nvel(1))/myu_loc_prev(:,nden)  !u0
 
    CALL c_diff_fast(pres_prev(:), dmyu_loc(:,:), d2myu_loc(:,:), myjl, mynloc, mymeth, 10, 1, 1, 1) 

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
                dmyu_loc(iloc(1:nloc),2) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(iloc(1:nloc),1) = dmyu_loc(iloc(1:nloc),2)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(iloc(1:nloc),2) = dmyu_loc(iloc(1:nloc),2)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(iloc(1:nloc),1)  = d2myu_loc(iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(iloc(1:nloc),2)  = d2myu_loc(iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                dmyu_loc(iloc(1:nloc),2) = d2myu_loc(iloc(1:nloc),1)/(d2myu_loc(iloc(1:nloc),1)-d2myu_loc(iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)

                DO jj=1,myne_loc
                   IF (jj .ne. neng) THEN
                      Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - dmyu_loc(iloc(1:nloc),1)
                      IF (jj .eq. nden) THEN
                         Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) + &
                                 myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)*du_diag_local(iloc(1:nloc),1)
                      ELSE IF(jj .eq. nvel(1)) THEN
                         Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - &
                                 myu_loc_prev(iloc(1:nloc),nvel(1))/myu_loc_prev(iloc(1:nloc),nden)*du_diag_local(iloc(1:nloc),1)
                      END IF
                   ELSE 
                      Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) = Drhs_diag_local((jj-1)*mynloc+iloc(1:nloc)) - dmyu_loc(iloc(1:nloc),1)*dmyu_loc(iloc(1:nloc),2)
                   END IF
                END DO
             END IF
          END IF
       END IF
    END DO
  END SUBROUTINE user_evolutionary_LODIslip_BC_Drhs_diag 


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
    CALL internal_rhs(temprhs_loc,myu_loc,1,0)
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

    IF (splitFBpress) THEN 
       CALL c_diff_fast(pres(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_BACKWARD, 10, 1, 1, 1)
       pres(:,locnvar) = dmyu_loc(1,:,1)
       CALL c_diff_fast(pres(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_FORWARD, 10, 1, 1, 1)
       IF (stepsplit) THEN
          d2myu_loc(1,:,2) = 1.0_pr
          d2myu_loc(1,:,1) = (SIGN(d2myu_loc(1,:,2), myu_loc(:,nspc(1))/myu_loc(:,nden) - Y_Xhalf) + 1.0_pr)/2.0_pr
       ELSE
          DO i=1,Nspec-1
             d2myu_loc(i+1,:,1) = myu_loc(:,nspc(i))/myu_loc(:,nden)
          END DO
          d2myu_loc(1,:,1) = (1.0_pr - SUM(d2myu_loc(2:Nspec,:,1),DIM=1))/MW_in(Nspec)
          DO i=1,Nspec-1
             d2myu_loc(1,:,1) = d2myu_loc(1,:,1) + d2myu_loc(i+1,:,1)/MW_in(i)
          END DO
          d2myu_loc(1,:,1)=d2myu_loc(2,:,1)/MW_in(1)/d2myu_loc(1,:,1)  !X
          d2myu_loc(1,:,1)=(d2myu_loc(1,:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
       END IF
       dmyu_loc(1,:,1) = d2myu_loc(1,:,1)*pres(:,locnvar) + (1.0_pr - d2myu_loc(1,:,1))*dmyu_loc(1,:,1)
       pres(:,locnvar) = myu_loc(:,nden) !dim+Nspec+1: rho
       CALL c_diff_fast(pres(:,2:locnvar), dmyu_loc(2:locnvar,:,:), d2myu_loc(2:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar-1, 1, locnvar-1)  
    ELSE
       CALL c_diff_fast(pres(:,1:locnvar), dmyu_loc(1:locnvar,:,:), d2myu_loc(1:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 
    END IF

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

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc(iloc(1:nloc),nden) !Y_Nspec
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)*cp_in(l)  !cp
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)/MW_in(l)  !R
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma=cp/(cp-R)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)/myu_loc(iloc(1:nloc),nden))  !c=SQRT(gamma*P/rho)
                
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
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) - faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * dP0(faceint)
                   charI(1:nloc,1)       = charI(1:nloc,1)       - faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * dP0(faceint)
                   charI(1:nloc,2)       = charI(1:nloc,2)       - faceval*MAX(0.0_pr,faceval*pres(iloc(1:nloc),2))* &
                                                                   (d2myu_loc(1,iloc(1:nloc),2)**2*drho0(faceint) - dP0(faceint))
                END IF

                IF (PLpinf) THEN
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres(iloc(1:nloc),1) - P0(faceint) )
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
                   charX(1:nloc,locnvar) = charX(1:nloc,locnvar) + dP0(faceint)*pres(iloc(1:nloc),2)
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
    CALL internal_Drhs(tempDrhs_loc,myu_loc,myu_loc_prev,mymeth,1,0)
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
       pres(nstp,1) = ( (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))*(cp_prev*R-cp*R_prev)/(cp_prev-R_prev)**2 +  &
                (myu_loc(nstp,neng)+0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden)**2*myu_loc(nstp,nden) -  &
                 SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))*myu_loc(nstp,nvel(1):nvel(dim)))/myu_loc_prev(nstp,nden) ) /  &
                (cp_prev/R_prev-1.0_pr) )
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

                IF (splitFBpress) THEN 
                   CALL c_diff_fast(pres(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_BACKWARD, 10, 1, 1, 1)
                   pres(:,locnvar) = dmyu_loc(1,:,1)
                   CALL c_diff_fast(pres(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_FORWARD, 10, 1, 1, 1)
                   IF (stepsplit) THEN
                      d2myu_loc(1,:,2) = 1.0_pr
                      d2myu_loc(1,:,1) = (SIGN(d2myu_loc(1,:,2), myu_loc_prev(:,nspc(1))/myu_loc_prev(:,nden) - Y_Xhalf) + 1.0_pr)/2.0_pr
                   ELSE
                      DO i=1,Nspec-1
                         d2myu_loc(i+1,:,1) = myu_loc_prev(:,nspc(i))/myu_loc_prev(:,nden)
                      END DO
                      d2myu_loc(1,:,1) = (1.0_pr - SUM(d2myu_loc(2:Nspec,:,1),DIM=1))/MW_in(Nspec)
                      DO i=1,Nspec-1
                         d2myu_loc(1,:,1) = d2myu_loc(1,:,1) + d2myu_loc(i+1,:,1)/MW_in(i)
                      END DO
                      d2myu_loc(1,:,1)=d2myu_loc(2,:,1)/MW_in(1)/d2myu_loc(1,:,1)  !X
                      d2myu_loc(1,:,1)=(d2myu_loc(1,:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
                   END IF
                   dmyu_loc(1,:,1) = d2myu_loc(1,:,1)*pres(:,locnvar) + (1.0_pr - d2myu_loc(1,:,1))*dmyu_loc(1,:,1)
                   pres(:,locnvar) = myu_loc(:,nden) !dim+Nspec+1: rho
                   CALL c_diff_fast(pres(:,2:locnvar), dmyu_loc(2:locnvar,:,:), d2myu_loc(2:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar-1, 1, locnvar-1)  
                ELSE
                   CALL c_diff_fast(pres(:,1:locnvar), dmyu_loc(1:locnvar,:,:), d2myu_loc(1:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 
                END IF

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0) 

                charI(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * &
                                       (d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1))
                DO ii=3,dim+Nspec
                   charI(1:nloc,ii) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * dmyu_loc(ii,iloc(1:nloc),1)
                END DO
                charI(1:nloc,locnvar) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * &
                                              (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) 
                charI(1:nloc,1) =       faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * &
                                              (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) 

                IF (splitFBpress) THEN 
                   CALL c_diff_fast(pres_prev(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_BACKWARD, 10, 1, 1, 1)
                   pres_prev(:,locnvar) = dmyu_loc(1,:,1)
                   CALL c_diff_fast(pres_prev(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_FORWARD, 10, 1, 1, 1)
                   IF (stepsplit) THEN
                      d2myu_loc(1,:,2) = 1.0_pr
                      d2myu_loc(1,:,1) = (SIGN(d2myu_loc(1,:,2), myu_loc_prev(:,nspc(1))/myu_loc_prev(:,nden) - Y_Xhalf) + 1.0_pr)/2.0_pr
                   ELSE
                      DO i=1,Nspec-1
                         d2myu_loc(i+1,:,1) = myu_loc_prev(:,nspc(i))/myu_loc_prev(:,nden)
                      END DO
                      d2myu_loc(1,:,1) = (1.0_pr - SUM(d2myu_loc(2:Nspec,:,1),DIM=1))/MW_in(Nspec)
                      DO i=1,Nspec-1
                         d2myu_loc(1,:,1) = d2myu_loc(1,:,1) + d2myu_loc(i+1,:,1)/MW_in(i)
                      END DO
                      d2myu_loc(1,:,1)=d2myu_loc(2,:,1)/MW_in(1)/d2myu_loc(1,:,1)  !X
                      d2myu_loc(1,:,1)=(d2myu_loc(1,:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
                   END IF
                   dmyu_loc(1,:,1) = d2myu_loc(1,:,1)*pres_prev(:,locnvar) + (1.0_pr - d2myu_loc(1,:,1))*dmyu_loc(1,:,1)
                   pres_prev(:,locnvar) = myu_loc_prev(:,nden) !dim+Nspec+1: rho
                   CALL c_diff_fast(pres_prev(:,2:locnvar), dmyu_loc(2:locnvar,:,:), d2myu_loc(2:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar-1, 1, locnvar-1)  
                ELSE
                   CALL c_diff_fast(pres_prev(:,1:locnvar), dmyu_loc(1:locnvar,:,:), d2myu_loc(1:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 
                END IF

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)
 
                dmyu_loc(2,iloc(1:nloc),2) = (-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)-(myu_loc_prev(iloc(1:nloc),nden)-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)) & 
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
                dmyu_loc(2,iloc(1:nloc),2) = 0.5_pr/DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)) * &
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
                   charI_prev(1:nloc,locnvar) = charI_prev(1:nloc,locnvar) - faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * dP0(faceint)
                   charI_prev(1:nloc,1)       = charI_prev(1:nloc,1)       - faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * dP0(faceint)
                   charI_prev(1:nloc,2)       = charI_prev(1:nloc,2)       - faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*(d2myu_loc(1,iloc(1:nloc),2)**2*drho0(faceint) - dP0(faceint))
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
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                                                             (pres(iloc(1:nloc),2) +  dmyu_loc(2,iloc(1:nloc),2)) * dP0(faceint)
                   charI(1:nloc,1)       = charI(1:nloc,1)       - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                                                             (pres(iloc(1:nloc),2) -  dmyu_loc(2,iloc(1:nloc),2)) * dP0(faceint)
                   charI(1:nloc,2)       = charI(1:nloc,2)       + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                                                ( -pres(iloc(1:nloc),2)*(d2myu_loc(1,iloc(1:nloc),2)**2*drho0(faceint) - dP0(faceint)) &
                                                                  -pres_prev(iloc(1:nloc),2)*2.0_pr*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),2)*drho0(faceint) )
                END IF

                IF (PLpinf) THEN
                   charI_prev(1:nloc,locnvar) = charI_prev(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                   charI_prev(1:nloc,1)       = charI_prev(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )

                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   (dmyu_loc(2,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(1,iloc(1:nloc),2)*pres(iloc(1:nloc),1))
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
                   charX_prev(1:nloc,locnvar) = charX_prev(1:nloc,locnvar) + dP0(faceint)*pres_prev(iloc(1:nloc),2)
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
                   charX(1:nloc,locnvar) = charX(1:nloc,locnvar) + dP0(faceint)*pres(iloc(1:nloc),2)
                END IF

                Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) - charX(1:nloc,1)
                DO ii=nvel(1),nvel(dim)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc))  & 
                                                            - pres_prev(iloc(1:nloc),ii-nvel(1)+2)*charX(1:nloc,1) - pres(iloc(1:nloc),ii-nvel(1)+2)*charX_prev(1:nloc,1) &
                                                            - myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,ii-nvel(1)+2) - myu_loc(iloc(1:nloc),nden)*charX_prev(1:nloc,ii-nvel(1)+2)
                END DO
                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) &
                      - 0.5_pr*SUM(pres_prev(iloc(1:nloc),2:dim+1)**2,DIM=2)*charX(1:nloc,1) - SUM(pres(iloc(1:nloc),2:dim+1)*pres_prev(iloc(1:nloc),2:dim+1),DIM=2)*charX_prev(1:nloc,1) &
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
    CALL internal_Drhs_diag(tempdiag_loc,myu_loc_prev,mymeth,1,0)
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
 
    IF (splitFBpress) THEN 
       CALL c_diff_fast(pres_prev(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_BACKWARD, 10, 1, 1, 1)
       pres_prev(:,3) = dmyu_loc(1,:,1)
       CALL c_diff_fast(pres_prev(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_FORWARD, 10, 1, 1, 1)
       IF (stepsplit) THEN
          d2myu_loc(1,:,2) = 1.0_pr
          d2myu_loc(1,:,1) = (SIGN(d2myu_loc(1,:,2), myu_loc_prev(:,nspc(1))/myu_loc_prev(:,nden) - Y_Xhalf) + 1.0_pr)/2.0_pr
       ELSE
          DO i=1,Nspec-1
             d2myu_loc(i+1,:,1) = myu_loc_prev(:,nspc(i))/myu_loc_prev(:,nden)
          END DO
          d2myu_loc(1,:,1) = (1.0_pr - SUM(d2myu_loc(2:Nspec,:,1),DIM=1))/MW_in(Nspec)
          DO i=1,Nspec-1
             d2myu_loc(1,:,1) = d2myu_loc(1,:,1) + d2myu_loc(i+1,:,1)/MW_in(i)
          END DO
          d2myu_loc(1,:,1)=d2myu_loc(2,:,1)/MW_in(1)/d2myu_loc(1,:,1)  !X
          d2myu_loc(1,:,1)=(d2myu_loc(1,:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
       END IF
       dmyu_loc(1,:,1) = d2myu_loc(1,:,1)*pres_prev(:,3) + (1.0_pr - d2myu_loc(1,:,1))*dmyu_loc(1,:,1)
       pres_prev(:,3) = myu_loc_prev(:,nden) !dim+Nspec+1: rho
       CALL c_diff_fast(pres_prev(:,2:3), dmyu_loc(2:3,:,:), d2myu_loc(2:3,:,:), myjl, mynloc, mymeth, 10, 2, 1, 2)  
    ELSE
       CALL c_diff_fast(pres_prev, dmyu_loc(:,:,:), d2myu_loc(:,:,:), myjl, mynloc, mymeth, 10, 3, 1, 3) ! dp0/dx, du0/dx, drho0/dx
    END IF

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

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2u_diag_local(iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1) !cp0
                d2u_diag_local(iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),2) !R0
                dmyu_loc(2,iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                dmyu_loc(1,iloc(1:nloc),2) = DSQRT(dmyu_loc(2,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)

                charI_prev(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * &
                                          (dmyu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(3,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1)) !u*(c^2*drho/dx - dp/dx)
                charI_prev(1:nloc,3) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2))) * &
                           (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)
                charI_prev(1:nloc,1) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2))) * &
                           (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)

                IF (pertchar) THEN   
                   charI_prev(1:nloc,3) = charI_prev(1:nloc,3) - faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2))) * dP0(faceint)
                   charI_prev(1:nloc,1) = charI_prev(1:nloc,1) - faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2))) * dP0(faceint)
                   charI_prev(1:nloc,2) = charI_prev(1:nloc,2) - faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*(dmyu_loc(1,iloc(1:nloc),2)**2*drho0(faceint) - dP0(faceint))
                END IF

                IF (PLpinf) THEN
                   charI_prev(1:nloc,3) = charI_prev(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   dmyu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                   charI_prev(1:nloc,1) = charI_prev(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
                         charI(1:nloc,3) = charI(1:nloc,3) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             (d2myu_loc(2,iloc(1:nloc),1) + d2myu_loc(1,iloc(1:nloc),2)) * dP0(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             (d2myu_loc(2,iloc(1:nloc),1) - d2myu_loc(1,iloc(1:nloc),2)) * dP0(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                                          ( -d2myu_loc(2,iloc(1:nloc),1)*(dmyu_loc(1,iloc(1:nloc),2)**2*drho0(faceint)-dP0(faceint)) &
                                                            -pres_prev(iloc(1:nloc),2)*2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint) )
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
                         charI(1:nloc,3) = charI(1:nloc,3) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             (d2myu_loc(2,iloc(1:nloc),1) + d2myu_loc(1,iloc(1:nloc),2)) * dP0(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             (d2myu_loc(2,iloc(1:nloc),1) - d2myu_loc(1,iloc(1:nloc),2)) * dP0(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) + (SIGN(1.0_pr,faceval*pres_prev(iloc(1:nloc),2))+1.0_pr)/2.0_pr * &
                                                           ( -d2myu_loc(2,iloc(1:nloc),1)*(dmyu_loc(1,iloc(1:nloc),2)**2*drho0(faceint)-dP0(faceint)) &
                                                             -pres_prev(iloc(1:nloc),2)*2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint) )
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
                         charI(1:nloc,3) = charI(1:nloc,3) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * dP0(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * dP0(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) - faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint)
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
                         charI(1:nloc,3) = charI(1:nloc,3) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * dP0(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * dP0(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) - faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint)
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
                         charI(1:nloc,3) = charI(1:nloc,3) - (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * dP0(faceint)
                         charI(1:nloc,1) = charI(1:nloc,1) + (SIGN(1.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2) ) )+1.0_pr)/2.0_pr * &
                                                             d2myu_loc(1,iloc(1:nloc),2) * dP0(faceint)
                         charI(1:nloc,2) = charI(1:nloc,2) - faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2))*2.0_pr*dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),2)*drho0(faceint)
                      END IF
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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

  SUBROUTINE user_evolutionary_LODI_addon_BC_rhs (myrhs_loc, myu_loc, myne_loc, mynloc, myjl, mymeth)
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
    CALL internal_rhs(temprhs_loc,myu_loc,0,1)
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

    IF (splitFBpress) THEN 
       CALL c_diff_fast(pres(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_BACKWARD, 10, 1, 1, 1)
       pres(:,locnvar) = dmyu_loc(1,:,1)
       CALL c_diff_fast(pres(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_FORWARD, 10, 1, 1, 1)
       IF (stepsplit) THEN
          d2myu_loc(1,:,2) = 1.0_pr
          d2myu_loc(1,:,1) = (SIGN(d2myu_loc(1,:,2), myu_loc(:,nspc(1))/myu_loc(:,nden) - Y_Xhalf) + 1.0_pr)/2.0_pr
       ELSE
          DO i=1,Nspec-1
             d2myu_loc(i+1,:,1) = myu_loc(:,nspc(i))/myu_loc(:,nden)
          END DO
          d2myu_loc(1,:,1) = (1.0_pr - SUM(d2myu_loc(2:Nspec,:,1),DIM=1))/MW_in(Nspec)
          DO i=1,Nspec-1
             d2myu_loc(1,:,1) = d2myu_loc(1,:,1) + d2myu_loc(i+1,:,1)/MW_in(i)
          END DO
          d2myu_loc(1,:,1)=d2myu_loc(2,:,1)/MW_in(1)/d2myu_loc(1,:,1)  !X
          d2myu_loc(1,:,1)=(d2myu_loc(1,:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
       END IF
       dmyu_loc(1,:,1) = d2myu_loc(1,:,1)*pres(:,locnvar) + (1.0_pr - d2myu_loc(1,:,1))*dmyu_loc(1,:,1)
       pres(:,locnvar) = myu_loc(:,nden) !dim+Nspec+1: rho
       CALL c_diff_fast(pres(:,2:locnvar), dmyu_loc(2:locnvar,:,:), d2myu_loc(2:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar-1, 1, locnvar-1)  
    ELSE
       CALL c_diff_fast(pres(:,1:locnvar), dmyu_loc(1:locnvar,:,:), d2myu_loc(1:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 
    END IF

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

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc(iloc(1:nloc),nden) !Y_Nspec
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)*cp_in(l)  !cp
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)/MW_in(l)  !R
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma=cp/(cp-R)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)/myu_loc(iloc(1:nloc),nden))  !c=SQRT(gamma*P/rho)

                IF (pertchar) THEN
                   dmyu_loc(1,iloc(1:nloc),1) = dmyu_loc(1,iloc(1:nloc),1) - dP0(faceint)
                   dmyu_loc(locnvar,iloc(1:nloc),1) = dmyu_loc(locnvar,iloc(1:nloc),1) - drho0(faceint)
                END IF

                charI(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres(iloc(1:nloc),2))*(d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1)) 
                       !u*(c^2*drho/dx - dp/dx)
                DO ii=3,dim+Nspec
                   charI(1:nloc,ii) = faceval*MAX(0.0_pr,faceval*pres(iloc(1:nloc),2))*dmyu_loc(ii,iloc(1:nloc),1)
                END DO
                charI(1:nloc,locnvar) = faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * &
                              (dmyu_loc(1,iloc(1:nloc),1) + myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)
                charI(1:nloc,1)       = faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * &
                              (dmyu_loc(1,iloc(1:nloc),1) - myu_loc(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u-c)*(dp/dx-rho*c*du/dx)

                IF (PLpinf) THEN
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres(iloc(1:nloc),1) - P0(faceint) )
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres(iloc(1:nloc),1) - P0(faceint) )
                END IF

                charX(1:nloc,1) = -0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*(charI(1:nloc,1)+charI(1:nloc,locnvar)+2.0_pr*charI(1:nloc,2))
                charX(1:nloc,2) = -0.5_pr/d2myu_loc(1,iloc(1:nloc),2)/myu_loc(iloc(1:nloc),nden)*(charI(1:nloc,locnvar)-charI(1:nloc,1))
                DO ii=3,dim+Nspec
                   charX(1:nloc,ii) = -charI(1:nloc,ii)
                END DO
                charX(1:nloc,locnvar) = -0.5_pr*(charI(1:nloc,locnvar)+charI(1:nloc,1))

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
  END SUBROUTINE user_evolutionary_LODI_addon_BC_rhs 

  SUBROUTINE user_evolutionary_LODI_addon_BC_Drhs (Dmyrhs_loc, myu_loc, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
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
    CALL internal_Drhs(tempDrhs_loc,myu_loc,myu_loc_prev,mymeth,0,1)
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
       pres(nstp,1) = ( (myu_loc_prev(nstp,neng)-0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden))*(cp_prev*R-cp*R_prev)/(cp_prev-R_prev)**2 +  &
                (myu_loc(nstp,neng)+0.5_pr*SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))**2)/myu_loc_prev(nstp,nden)**2*myu_loc(nstp,nden) -  &
                 SUM(myu_loc_prev(nstp,nvel(1):nvel(dim))*myu_loc(nstp,nvel(1):nvel(dim)))/myu_loc_prev(nstp,nden) ) /  &
                (cp_prev/R_prev-1.0_pr) )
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

                IF (splitFBpress) THEN 
                   CALL c_diff_fast(pres(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_BACKWARD, 10, 1, 1, 1)
                   pres(:,locnvar) = dmyu_loc(1,:,1)
                   CALL c_diff_fast(pres(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_FORWARD, 10, 1, 1, 1)
                   IF (stepsplit) THEN
                      d2myu_loc(1,:,2) = 1.0_pr
                      d2myu_loc(1,:,1) = (SIGN(d2myu_loc(1,:,2), myu_loc_prev(:,nspc(1))/myu_loc_prev(:,nden) - Y_Xhalf) + 1.0_pr)/2.0_pr
                   ELSE
                      DO i=1,Nspec-1
                         d2myu_loc(i+1,:,1) = myu_loc_prev(:,nspc(i))/myu_loc_prev(:,nden)
                      END DO
                      d2myu_loc(1,:,1) = (1.0_pr - SUM(d2myu_loc(2:Nspec,:,1),DIM=1))/MW_in(Nspec)
                      DO i=1,Nspec-1
                         d2myu_loc(1,:,1) = d2myu_loc(1,:,1) + d2myu_loc(i+1,:,1)/MW_in(i)
                      END DO
                      d2myu_loc(1,:,1)=d2myu_loc(2,:,1)/MW_in(1)/d2myu_loc(1,:,1)  !X
                      d2myu_loc(1,:,1)=(d2myu_loc(1,:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
                   END IF
                   dmyu_loc(1,:,1) = d2myu_loc(1,:,1)*pres(:,locnvar) + (1.0_pr - d2myu_loc(1,:,1))*dmyu_loc(1,:,1)
                   pres(:,locnvar) = myu_loc(:,nden) !dim+Nspec+1: rho
                   CALL c_diff_fast(pres(:,2:locnvar), dmyu_loc(2:locnvar,:,:), d2myu_loc(2:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar-1, 1, locnvar-1)  
                ELSE
                   CALL c_diff_fast(pres(:,1:locnvar), dmyu_loc(1:locnvar,:,:), d2myu_loc(1:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 
                END IF

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0) 

                charI(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * &
                                       (d2myu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(locnvar,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1))
                DO ii=3,dim+Nspec
                   charI(1:nloc,ii) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * dmyu_loc(ii,iloc(1:nloc),1)
                END DO
                charI(1:nloc,locnvar) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * &
                                              (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) 
                charI(1:nloc,1) =       faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * &
                                              (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*d2myu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1)) 

                IF (splitFBpress) THEN 
                   CALL c_diff_fast(pres_prev(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_BACKWARD, 10, 1, 1, 1)
                   pres_prev(:,locnvar) = dmyu_loc(1,:,1)
                   CALL c_diff_fast(pres_prev(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_FORWARD, 10, 1, 1, 1)
                   IF (stepsplit) THEN
                      d2myu_loc(1,:,2) = 1.0_pr
                      d2myu_loc(1,:,1) = (SIGN(d2myu_loc(1,:,2), myu_loc_prev(:,nspc(1))/myu_loc_prev(:,nden) - Y_Xhalf) + 1.0_pr)/2.0_pr
                   ELSE
                      DO i=1,Nspec-1
                         d2myu_loc(i+1,:,1) = myu_loc_prev(:,nspc(i))/myu_loc_prev(:,nden)
                      END DO
                      d2myu_loc(1,:,1) = (1.0_pr - SUM(d2myu_loc(2:Nspec,:,1),DIM=1))/MW_in(Nspec)
                      DO i=1,Nspec-1
                         d2myu_loc(1,:,1) = d2myu_loc(1,:,1) + d2myu_loc(i+1,:,1)/MW_in(i)
                      END DO
                      d2myu_loc(1,:,1)=d2myu_loc(2,:,1)/MW_in(1)/d2myu_loc(1,:,1)  !X
                      d2myu_loc(1,:,1)=(d2myu_loc(1,:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
                   END IF
                   dmyu_loc(1,:,1) = d2myu_loc(1,:,1)*pres_prev(:,locnvar) + (1.0_pr - d2myu_loc(1,:,1))*dmyu_loc(1,:,1)
                   pres_prev(:,locnvar) = myu_loc_prev(:,nden) !dim+Nspec+1: rho
                   CALL c_diff_fast(pres_prev(:,2:locnvar), dmyu_loc(2:locnvar,:,:), d2myu_loc(2:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar-1, 1, locnvar-1)  
                ELSE
                   CALL c_diff_fast(pres_prev(:,1:locnvar), dmyu_loc(1:locnvar,:,:), d2myu_loc(1:locnvar,:,:), myjl, mynloc, mymeth, 10, locnvar, 1, locnvar) 
                END IF

                IF (pertchar) THEN
                   dmyu_loc(1,iloc(1:nloc),1) = dmyu_loc(1,iloc(1:nloc),1) - dP0(faceint)
                   dmyu_loc(locnvar,iloc(1:nloc),1) = dmyu_loc(locnvar,iloc(1:nloc),1) - drho0(faceint)
                END IF

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)
 
                dmyu_loc(2,iloc(1:nloc),2) = (-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)-(myu_loc_prev(iloc(1:nloc),nden)-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)) & 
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
                dmyu_loc(2,iloc(1:nloc),2) = 0.5_pr/DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)) * &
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

                IF (PLpinf) THEN
                   charI_prev(1:nloc,locnvar) = charI_prev(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                   charI_prev(1:nloc,1)       = charI_prev(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )

                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   (dmyu_loc(2,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(1,iloc(1:nloc),2)*pres(iloc(1:nloc),1))
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   (dmyu_loc(2,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(1,iloc(1:nloc),2)*pres(iloc(1:nloc),1))
                END IF

                charX_prev(1:nloc,1) = -0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*(charI_prev(1:nloc,1)+charI_prev(1:nloc,locnvar)+2.0_pr*charI_prev(1:nloc,2))
                charX_prev(1:nloc,2) = -0.5_pr/d2myu_loc(1,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden)*(charI_prev(1:nloc,locnvar)-charI_prev(1:nloc,1))
                DO ii=3,dim+Nspec
                   charX_prev(1:nloc,ii) = -charI_prev(1:nloc,ii)
                END DO
                charX_prev(1:nloc,locnvar) = -0.5_pr*(charI_prev(1:nloc,locnvar)+charI_prev(1:nloc,1))

                charX(1:nloc,1) = - ( 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)**2*(charI(1:nloc,1)+charI(1:nloc,locnvar)+2.0_pr*charI(1:nloc,2)) &
                                  - charX_prev(1:nloc,1)*2.0_pr*dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2) )
                charX(1:nloc,2) = - ( 0.5_pr/d2myu_loc(1,iloc(1:nloc),2)/myu_loc_prev(iloc(1:nloc),nden) * &
                       (charI(1:nloc,locnvar) - charI(1:nloc,1) - (myu_loc(iloc(1:nloc),nden)/myu_loc_prev(iloc(1:nloc),nden) + dmyu_loc(2,iloc(1:nloc),2)/d2myu_loc(1,iloc(1:nloc),2)) * &
                       (charI_prev(1:nloc,locnvar)-charI_prev(1:nloc,1))) )
                DO ii=3,dim+Nspec
                   charX(1:nloc,ii) = -charI(1:nloc,ii)
                END DO
                charX(1:nloc,locnvar) = -0.5_pr*(charI(1:nloc,locnvar)+charI(1:nloc,1))

                Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((nden-1)*mynloc+iloc(1:nloc)) - charX(1:nloc,1)
                DO ii=nvel(1),nvel(dim)
                   Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((ii-1)*mynloc+iloc(1:nloc))  & 
                                                            - pres_prev(iloc(1:nloc),ii-nvel(1)+2)*charX(1:nloc,1) - pres(iloc(1:nloc),ii-nvel(1)+2)*charX_prev(1:nloc,1) &
                                                            - myu_loc_prev(iloc(1:nloc),nden)*charX(1:nloc,ii-nvel(1)+2) - myu_loc(iloc(1:nloc),nden)*charX_prev(1:nloc,ii-nvel(1)+2)
                END DO
                Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) = Dmyrhs_loc((neng-1)*mynloc+iloc(1:nloc)) &
                      - 0.5_pr*SUM(pres_prev(iloc(1:nloc),2:dim+1)**2,DIM=2)*charX(1:nloc,1) - SUM(pres(iloc(1:nloc),2:dim+1)*pres_prev(iloc(1:nloc),2:dim+1),DIM=2)*charX_prev(1:nloc,1) &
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
  END SUBROUTINE user_evolutionary_LODI_addon_BC_Drhs 

  SUBROUTINE user_evolutionary_LODI_addon_BC_Drhs_diag (Drhs_diag_local, myu_loc_prev, myne_loc, mynloc, myjl, mymeth)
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
    CALL internal_Drhs_diag(tempdiag_loc,myu_loc_prev,mymeth,0,1)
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
 
    IF (splitFBpress) THEN 
       CALL c_diff_fast(pres_prev(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_BACKWARD, 10, 1, 1, 1)
       pres_prev(:,3) = dmyu_loc(1,:,1)
       CALL c_diff_fast(pres_prev(:,1), dmyu_loc(1,:,:), d2myu_loc(1,:,:), myjl, mynloc, mymeth+BIASING_FORWARD, 10, 1, 1, 1)
       IF (stepsplit) THEN
          d2myu_loc(1,:,2) = 1.0_pr
          d2myu_loc(1,:,1) = (SIGN(d2myu_loc(1,:,2), myu_loc_prev(:,nspc(1))/myu_loc_prev(:,nden) - Y_Xhalf) + 1.0_pr)/2.0_pr
       ELSE
          DO i=1,Nspec-1
             d2myu_loc(i+1,:,1) = myu_loc_prev(:,nspc(i))/myu_loc_prev(:,nden)
          END DO
          d2myu_loc(1,:,1) = (1.0_pr - SUM(d2myu_loc(2:Nspec,:,1),DIM=1))/MW_in(Nspec)
          DO i=1,Nspec-1
             d2myu_loc(1,:,1) = d2myu_loc(1,:,1) + d2myu_loc(i+1,:,1)/MW_in(i)
          END DO
          d2myu_loc(1,:,1)=d2myu_loc(2,:,1)/MW_in(1)/d2myu_loc(1,:,1)  !X
          d2myu_loc(1,:,1)=(d2myu_loc(1,:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
       END IF
       dmyu_loc(1,:,1) = d2myu_loc(1,:,1)*pres_prev(:,3) + (1.0_pr - d2myu_loc(1,:,1))*dmyu_loc(1,:,1)
       pres_prev(:,3) = myu_loc_prev(:,nden) !dim+Nspec+1: rho
       CALL c_diff_fast(pres_prev(:,2:3), dmyu_loc(2:3,:,:), d2myu_loc(2:3,:,:), myjl, mynloc, mymeth, 10, 2, 1, 2)  
    ELSE
       CALL c_diff_fast(pres_prev, dmyu_loc(:,:,:), d2myu_loc(:,:,:), myjl, mynloc, mymeth, 10, 3, 1, 3) ! dp0/dx, du0/dx, drho0/dx
    END IF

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

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2u_diag_local(iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1) !cp0
                d2u_diag_local(iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),2) !R0
                dmyu_loc(2,iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                dmyu_loc(1,iloc(1:nloc),2) = DSQRT(dmyu_loc(2,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)

                IF (pertchar) THEN
                   dmyu_loc(1,iloc(1:nloc),1) = dmyu_loc(1,iloc(1:nloc),1) - dP0(faceint)
                   dmyu_loc(3,iloc(1:nloc),1) = dmyu_loc(3,iloc(1:nloc),1) - drho0(faceint)
                END IF

                charI_prev(1:nloc,2) = faceval*MAX(0.0_pr,faceval*pres_prev(iloc(1:nloc),2)) * &
                                          (dmyu_loc(1,iloc(1:nloc),2)**2*dmyu_loc(3,iloc(1:nloc),1) - dmyu_loc(1,iloc(1:nloc),1)) !u*(c^2*drho/dx - dp/dx)
                charI_prev(1:nloc,3) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2))) * &
                           (dmyu_loc(1,iloc(1:nloc),1) + myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)
                charI_prev(1:nloc,1) = faceval*MAX(0.0_pr,faceval*(pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2))) * &
                           (dmyu_loc(1,iloc(1:nloc),1) - myu_loc_prev(iloc(1:nloc),nden)*dmyu_loc(1,iloc(1:nloc),2)*dmyu_loc(2,iloc(1:nloc),1))  !(u+c)*(dp/dx+rho*c*du/dx)

                IF (PLpinf) THEN
                   charI_prev(1:nloc,3) = charI_prev(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   dmyu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                   charI_prev(1:nloc,1) = charI_prev(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   dmyu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                END IF

                charX_prev(1:nloc,1) = 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2*(charI_prev(1:nloc,1)+charI_prev(1:nloc,3)+2.0_pr*charI_prev(1:nloc,2))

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
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF
                      charX(1:nloc,1) = - ( 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*charX_prev(1:nloc,1) )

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
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF
                      charX(1:nloc,1) = - ( 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*charX_prev(1:nloc,1) )
                      charX(1:nloc,2) = - ( 0.5_pr/myu_loc_prev(iloc(1:nloc),nden)/dmyu_loc(1,iloc(1:nloc),2) * (charI(1:nloc,3)-charI(1:nloc,1) - &
                                                     d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*(charI_prev(1:nloc,3)-charI_prev(1:nloc,1))) )
   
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
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF
                      charX(1:nloc,1) = - ( 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*charX_prev(1:nloc,1) )
                      charX(1:nloc,3) = -charI(1:nloc,4)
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
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF
                      charX(1:nloc,1) = - ( 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*charX_prev(1:nloc,1) )
                      charX(1:nloc,2) = - ( 0.5_pr/myu_loc_prev(iloc(1:nloc),nden)/dmyu_loc(1,iloc(1:nloc),2) * (charI(1:nloc,3)-charI(1:nloc,1) - &
                                                     d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*(charI_prev(1:nloc,3)-charI_prev(1:nloc,1))) )
                      charX(1:nloc,3) = -0.5_pr*(charI(1:nloc,1)+charI(1:nloc,3))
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
                      IF (PLpinf) THEN
                         charI(1:nloc,3) = charI(1:nloc,3) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - dmyu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + dmyu_loc(1,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                      END IF
                      charX(1:nloc,1) = - ( 0.5_pr/dmyu_loc(1,iloc(1:nloc),2)**2 * (charI(1:nloc,1)+charI(1:nloc,3)+2.0_pr*charI(1:nloc,2)) - &
                                                     2.0_pr*d2myu_loc(1,iloc(1:nloc),2)/dmyu_loc(1,iloc(1:nloc),2)*charX_prev(1:nloc,1) )
                      charX(1:nloc,3) = -charI(1:nloc,4)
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
  END SUBROUTINE user_evolutionary_LODI_addon_BC_Drhs_diag 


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
    CALL internal_rhs(temprhs_loc,myu_loc,dim,0)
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

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc(iloc(1:nloc),nden) !Y_Nspec
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)*cp_in(l)  !cp
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)/MW_in(l)  !R
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma=cp/(cp-R)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)/myu_loc(iloc(1:nloc),nden))  !c=SQRT(gamma*P/rho)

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
                      charI(1:nloc,locnvar) = charI(1:nloc,locnvar) - faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2))) * dP0(faceint)
                      charI(1:nloc,1)       = charI(1:nloc,1)       - faceval*MAX(0.0_pr,faceval*(pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2))) * dP0(faceint)
                      charI(1:nloc,2)       = charI(1:nloc,2)       - faceval*MAX(0.0_pr,faceval*pres(iloc(1:nloc),2)) * (d2myu_loc(1,iloc(1:nloc),2)**2*drho0(faceint) - dP0(faceint))
                END IF

                IF (PLpinf) THEN
                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres(iloc(1:nloc),1) - P0(faceint) )
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
    CALL internal_Drhs(tempDrhs_loc,myu_loc,myu_loc_prev,mymeth,dim,0)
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

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0) 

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

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)
 
                d2myu_loc(4,iloc(1:nloc),2) = (-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2) - (myu_loc_prev(iloc(1:nloc),nden)-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)) & 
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
                d2myu_loc(4,iloc(1:nloc),2) = 0.5_pr/DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)) * &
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
                                                                   (1.0_pr-maxMa**2) * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                   charI_prev(1:nloc,1)       = charI_prev(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   d2myu_loc(1,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )

                   charI(1:nloc,locnvar) = charI(1:nloc,locnvar) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) + d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
                                                                   (dmyu_loc(2,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(1,iloc(1:nloc),2)*pres(iloc(1:nloc),1))
                   charI(1:nloc,1)       = charI(1:nloc,1)       + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(1,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
    CALL internal_Drhs_diag(tempdiag_loc,myu_loc_prev,mymeth,dim,0)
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

                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2u_diag_local(iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1) !cp0
                d2u_diag_local(iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),2) !R0
                d2myu_loc(4,iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(3,iloc(1:nloc),2) = DSQRT(d2myu_loc(4,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)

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
                                                                   (1.0_pr-maxMa**2) * &
                                                                   d2myu_loc(3,iloc(1:nloc),2) * (pres_prev(iloc(1:nloc),1) - P0(faceint) )
                   charI_prev(1:nloc,1) = charI_prev(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
                                                                   (1.0_pr-maxMa**2) * &
                                                              (d2myu_loc(1,iloc(1:nloc),2)*(pres_prev(iloc(1:nloc),1) - P0(faceint) ) + d2myu_loc(3,iloc(1:nloc),2)*d2myu_loc(1,iloc(1:nloc),1))
                         charI(1:nloc,1) = charI(1:nloc,1) + (1.0_pr-SIGN(1.0_pr,faceval* (pres_prev(iloc(1:nloc),2) - d2myu_loc(3,iloc(1:nloc),2)) ))/2.0_pr * pBcoef * &
                                                                   (1.0_pr-maxMa**2) * &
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
                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc(iloc(1:nloc),nden) !Y_Nspec
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)*cp_in(l)  !cp
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc(iloc(1:nloc),nspc(l))/myu_loc(iloc(1:nloc),nden)/MW_in(l)  !R
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma=cp/(cp-R)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres(iloc(1:nloc),1)/myu_loc(iloc(1:nloc),nden))  !c=SQRT(gamma*P/rho)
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
                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)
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
                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2myu_loc(1,iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                d2myu_loc(1,iloc(1:nloc),2) = DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)
 
                dmyu_loc(2,iloc(1:nloc),2) = (-SUM(myu_loc(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2) - (myu_loc_prev(iloc(1:nloc),nden)-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)) & 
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
                dmyu_loc(2,iloc(1:nloc),2) = 0.5_pr/DSQRT(d2myu_loc(1,iloc(1:nloc),1)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden)) * &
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
                d2myu_loc(1,iloc(1:nloc),1) = 1.0_pr-SUM(myu_loc_prev(iloc(1:nloc),nspc(1):nspc(Nspec-1)),DIM=2)/myu_loc_prev(iloc(1:nloc),nden) !Y_Nspec 0
                d2myu_loc(2,iloc(1:nloc),1) = d2myu_loc(1,iloc(1:nloc),1)*cp_in(Nspec)  !cp_Nspec 0
                d2myu_loc(2,iloc(1:nloc),2) = d2myu_loc(1,iloc(1:nloc),1)/MW_in(Nspec)  !R_Nspec 0
                DO l=1,Nspec-1
                   d2myu_loc(2,iloc(1:nloc),1)  = d2myu_loc(2,iloc(1:nloc),1)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)*cp_in(l)  !cp 0
                   d2myu_loc(2,iloc(1:nloc),2)  = d2myu_loc(2,iloc(1:nloc),2)  + myu_loc_prev(iloc(1:nloc),nspc(l))/myu_loc_prev(iloc(1:nloc),nden)/MW_in(l)  !R 0 
                END DO
                d2u_diag_local(iloc(1:nloc),1) = d2myu_loc(2,iloc(1:nloc),1) !cp0
                d2u_diag_local(iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),2) !R0
                dmyu_loc(2,iloc(1:nloc),2) = d2myu_loc(2,iloc(1:nloc),1)/(d2myu_loc(2,iloc(1:nloc),1)-d2myu_loc(2,iloc(1:nloc),2))  !gamma0=cp0/(cp0-R0)
                dmyu_loc(1,iloc(1:nloc),2) = DSQRT(dmyu_loc(2,iloc(1:nloc),2)*pres_prev(iloc(1:nloc),1)/myu_loc_prev(iloc(1:nloc),nden))  !c0=SQRT(gamma0*P0/rho0)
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
             myu_zer(i,nden)                  = bndvals(nden,1)                      *DEXP(-pureg(2)/pureR(2)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,1)))
             myu_zer(i,neng)                  = bndvals(nprs,1)/(puregamma(2)-1.0_pr)*DEXP(-pureg(2)/pureR(2)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,1)))
             myu_zer(i,nspc(1):nspc(Nspec-1)) = bndvals(nspc(1):nspc(Nspec-1),1)     *DEXP(-pureg(2)/pureR(2)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,1)))
         ELSE IF (x(i,1)>=0.0_pr) THEN
             myu_zer(i,nden)                  = bndvals(nden,2)                      *DEXP(-pureg(1)/pureR(1)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,2)))
             myu_zer(i,neng)                  = bndvals(nprs,2)/(puregamma(1)-1.0_pr)*DEXP(-pureg(1)/pureR(1)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,2)))
             myu_zer(i,nspc(1):nspc(Nspec-1)) = bndvals(nspc(1):nspc(Nspec-1),2)     *DEXP(-pureg(1)/pureR(1)/Tconst*(x(i,1)-bndvals(dim+Nspec+3,2)))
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


  SUBROUTINE user_bufferfunc (bigU, mynloc)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc
    REAL (pr), DIMENSION (mynloc,2), INTENT(INOUT) :: bigU

    INTEGER :: ie, i, shift, stri, stpi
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
  END SUBROUTINE user_bufferfunc 

  SUBROUTINE user_bufferRe (ReU, mynloc)
    IMPLICIT NONE
    INTEGER , INTENT (IN) :: mynloc
    REAL (pr), DIMENSION (mynloc), INTENT(INOUT) :: ReU
    REAL (pr), DIMENSION (mynloc,2) :: bigU

    IF (dobuffRe) THEN
       CALL user_bufferfunc(bigU, mynloc)
       ReU(:) = bigU(:,1) + bigU(:,2)
       ReU(:) = 1.0_pr + (Re/Rebnd-1.0_pr)*ReU(:)
    ELSE
       ReU(:) = 1.0_pr
    END IF
  END SUBROUTINE user_bufferRe 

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
                                           bigU(:,2)*bndvals(nden,2)*DEXP(-pureg(1)/pureR(1)/Tconst*(x(:,1)-bndvals(dim+Nspec+3,2))) - &
                                           bigU(:,1)*bndvals(nden,1)*DEXP(-pureg(2)/pureR(2)/Tconst*(x(:,1)-bndvals(dim+Nspec+3,1))) )
          ELSE IF (ie == neng) THEN
             myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - buffSig*( (bigU(:,2)+bigU(:,1))*myu_loc(:,ie) - &
                                           bigU(:,2)*bndvals(nprs,2)/(puregamma(1)-1.0_pr)*DEXP(-pureg(1)/pureR(1)/Tconst*(x(:,1)-bndvals(dim+Nspec+3,2))) - &
                                           bigU(:,1)*bndvals(nprs,1)/(puregamma(2)-1.0_pr)*DEXP(-pureg(2)/pureR(2)/Tconst*(x(:,1)-bndvals(dim+Nspec+3,1))) )
          ELSE IF (ie >= nspc(1) .AND. ie <= nspc(Nspec-1)) THEN
             myrhs_loc(shift+1:shift+mynloc) = myrhs_loc(shift+1:shift+mynloc) - buffSig*( (bigU(:,2)+bigU(:,1))*myu_loc(:,ie) - &
                                           bigU(:,2)*bndvals(ie,2)*DEXP(-pureg(1)/pureR(1)/Tconst*(x(:,1)-bndvals(dim+Nspec+3,2))) - &
                                           bigU(:,1)*bndvals(ie,1)*DEXP(-pureg(2)/pureR(2)/Tconst*(x(:,1)-bndvals(dim+Nspec+3,1))) )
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

  SUBROUTINE internal_rhs_evol (int_rhs,u_integrated)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_rhs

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
    !
    !--Form right hand side of Euler Equations
    !
    DO j = 1, dim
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
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu*( du(i,nstp,j)+du(j,nstp,i) )! rho*u_i*u_j - 2*mu*S_ij/Re  
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr*mu*p(nstp) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, dim
                F(nstp,neng,j) =  F(nstp,neng,j) - mu*( du(i,nstp,j)+du(j,nstp,i) )*v(nstp,i) ! (e+p)*u_j - u_i*2*mu*S_ij/Re 
             END DO
                             ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr*mu*p(nstp)*v(nstp,j) - kk*du(dim+1,nstp,j)
                                                                                           ! mu(:)/Pra/(gamma-1.0_pr)*du(dim+1,:,j)
             DO l=1,Nspec-1
                F(nstp,neng,j) =  F(nstp,neng,j) - u_integrated(nstp,nden)*cp_in(l)*v(nstp,dim+1)*bD*du(dim+1+l,nstp,j)
             END DO
             F(nstp,neng,j) =  F(nstp,neng,j) + &
                        u_integrated(nstp,nden)*cp_in(Nspec)*v(nstp,dim+1)*bD*SUM(du(dim+2:dim+Nspec,nstp,j))
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - u_integrated(nstp,nden)*bD*du(dim+1+l,nstp,j)
             END DO
          END DO
       END DO
    END IF
    IF (GRAV) THEN    
      shift = (neng-1)*ng   
      DO j=1,dim
         DO l=1,Nspec-1
            int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng)-v(:,dim+1+l)*u_integrated(:,nvel(j))*gr_in(l+Nspec*(j-1))
         END DO
         int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - (1.0_pr-SUM(v(:,dim+2:dim+Nspec),DIM=2))*u_integrated(:,nvel(j))*gr_in(Nspec+Nspec*(j-1))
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
             int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))*u_integrated(:,nspc(l))
          END DO
          int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - &
                        gr_in(Nspec+Nspec*(j-1))*(u_integrated(:,nden)-SUM(u_integrated(:,nspc(1):nspc(Nspec-1)),DIM=2))
       END IF
    END DO

  END SUBROUTINE internal_rhs_evol

  SUBROUTINE internal_Drhs_evol (int_Drhs, u, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_Drhs

    INTEGER :: i, j, l, ie, shift, nstp
    REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: F
    REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: v, v_prev ! velocity components + temperature
    REAL (pr) :: mu, R, kk, cp, bD, mu_prev, R_prev, kk_prev, cp_prev, bD_prev,curY,curY_prev
    REAL (pr), ALLOCATABLE, DIMENSION (:) :: p, p_prev

    ALLOCATE(du(MAX(ne,dim+Nspec),ng,dim),d2u(MAX(ne,dim+Nspec),ng,dim))
    ALLOCATE(F(ng,n_integrated,dim))
    ALLOCATE(v(ng,dim+Nspec),v_prev(ng,dim+Nspec))
    ALLOCATE(p(ng),p_prev(ng))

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
       p(nstp) = ( (u_prev(nstp,neng)-0.5_pr*SUM(u_prev(nstp,nvel(1):nvel(dim))**2)/u_prev(nstp,nden))*(cp_prev*R-cp*R_prev)/(cp_prev-R_prev)**2 +  &
                (u(nstp,neng)+0.5_pr*SUM(u_prev(nstp,nvel(1):nvel(dim))**2)/u_prev(nstp,nden)**2*u(nstp,nden) -  &
                 SUM(u_prev(nstp,nvel(1):nvel(dim))*u(nstp,nvel(1):nvel(dim)))/u_prev(nstp,nden) ) /  &
                (cp_prev/R_prev-1.0_pr) )
       v_prev(nstp,dim+1) = p_prev(nstp)/R_prev/u_prev(nstp,nden)!Temperature
       v(nstp,dim+1) = 1.0_pr/R_prev/u_prev(nstp,nden)*(p(nstp)-p_prev(nstp)*(R/R_prev+u(nstp,nden)/u_prev(nstp,nden)))!Temperature
    END DO
   !
    !--Form right hand side of Euler Equations
    !
    DO j = 1, dim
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
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu_prev*(du(i,nstp,j)+du(j,nstp,i))!mu_prev(:)*( du(i,:,j)+du(j,:,i) )! rho*u_i*u_j - 2*mu*S_ij/Re   
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr*(mu_prev*p(nstp)) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, dim
                F(nstp,neng,j) =  F(nstp,neng,j) - mu_prev*(du(i,nstp,j)+du(j,nstp,i))*v_prev(nstp,i)!  
             END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr*mu_prev*p(nstp)*v_prev(nstp,j) - kk_prev*du(dim+1,nstp,j)
             DO l=1,Nspec-1 
                F(nstp,neng,j) =  F(nstp,neng,j) - bD_prev*u_prev(nstp,nden)*du(dim+1+l,nstp,j)*cp_in(l)*v_prev(nstp,dim+1)
             END DO
             F(nstp,neng,j) =  F(nstp,neng,j) + bD_prev*u_prev(nstp,nden)*SUM(du(dim+2:dim+Nspec,nstp,j))*cp_in(Nspec)*v_prev(nstp,dim+1)
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - bd_prev*u_prev(nstp,nden)*du(dim+1+l,nstp,j)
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
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu*( du(i,nstp,j)+du(j,nstp,i) )! rho*u_i*u_j - 2*mu'*S_ij/Re  
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr*mu*p(nstp) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu'*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, dim
                F(nstp,neng,j) =  F(nstp,neng,j) - ( du(i,nstp,j)+du(j,nstp,i) )*(mu_prev*v(nstp,i)+mu*v_prev(nstp,i))
             END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr*p(nstp)*(mu_prev*v(nstp,j)+mu*v_prev(nstp,j)) - kk*du(dim+1,nstp,j)
             DO l=1,Nspec-1
                F(nstp,neng,j) =  F(nstp,neng,j) - cp_in(l)*du(dim+1+l,nstp,j)* &
                            (u_prev(nstp,nden)*v_prev(nstp,dim+1)*bD+u_prev(nstp,nden)*v(nstp,dim+1)*bD_prev+u(nstp,nden)*v_prev(nstp,dim+1)*bD_prev)
             END DO 
             F(nstp,neng,j) =  F(nstp,neng,j) + cp_in(Nspec)*SUM(du(dim+2:dim+Nspec,nstp,j))* &
                            (u(nstp,nden)*v_prev(nstp,dim+1)*bD_prev+u_prev(nstp,nden)*v(nstp,dim+1)*bD_prev+u_prev(nstp,nden)*v_prev(nstp,dim+1)*bD)
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - du(dim+1+l,nstp,j)*(u_prev(nstp,nden)*bD+u(nstp,nden)*bd_prev)
             END DO 
          END DO
       END DO
    END IF
   
   IF (GRAV) THEN
      shift = (neng-1)*ng
      DO j=1,dim
         DO l=1,Nspec-1
            int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-gr_in(l+Nspec*(j-1))*(v_prev(:,dim+1+l)*u(:,nvel(j))+v(:,dim+1+l)*u_prev(:,nvel(j)))
         END DO
         int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-gr_in(Nspec+Nspec*(j-1))*  &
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
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))*u(:,nspc(l))
          END DO
          int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(Nspec+Nspec*(j-1))*(u(:,nden)-SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2))
       END IF
    END DO
    DEALLOCATE(du,d2u)
    DEALLOCATE(F)
    DEALLOCATE(v,v_prev)
    DEALLOCATE(p,p_prev)
  END SUBROUTINE internal_Drhs_evol

  SUBROUTINE internal_Drhs_diag_evol (int_diag,u_prev,meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev

    INTEGER :: i, j, l, ll, ie, shift, nstp
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag
    REAL (pr), DIMENSION (Nspec-1,ng,dim) :: du, d2u
!
! User defined variables
!
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng, Nspec-1) :: v_prev
    REAL (pr) :: mu_prev, R_prev, kk_prev, cp_prev, bD_prev, curY_prev

    int_diag = 0.0_pr
    F(:,:,:) = 0.0_pr
    !
    ! Calculate Diagonal derivative term
    !
    DO l=1,Nspec-1
       v_prev(:,l) = u_prev(:,nspc(l))/u_prev(:,nden)  ! Y1
    END DO
    CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, meth, meth, -11)
    !
    !--Form right hand side of Euler Equations
    !
    DO j = 1, dim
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
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + u_prev(nstp,nvel(j))/u_prev(nstp,nden)*(1.0_pr-R_prev/(cp_prev-R_prev)) 
                                       ! REPLACED...+ u_prev(nstp,j+1)/u_prev(nstp,1) - u_prev(nstp,j+1)/u_prev(nstp,1)/(cp_prev/R_prev-1.0_pr) 
                                       ! (rho*u_i^2)'+p', first term from convective when i=j    A*,B
          F(nstp,neng,j) = F(nstp,neng,j) + cp_prev/(cp_prev-R_prev)*u_prev(nstp,nvel(j))/u_prev(nstp,nden) 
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
                F(nstp,neng,j) =  F(nstp,neng,j) - bD_prev*du(l,nstp,j)*(cp_in(l)/(cp_prev-R_prev)) 
             END DO 
             F(nstp,neng,j) =  F(nstp,neng,j) + bD_prev*SUM(du(1:Nspec-1,nstp,j))*(cp_in(Nspec)/(cp_prev-R_prev))  !G
          END DO
       END DO
    END IF
    DO j = 1, dim
        DO i = 1, dim+1+Nspec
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
                   int_diag(shift+nstp) = int_diag(shift+nstp) + mu_prev/u_prev(nstp,nden)*d2u_diag(nstp,j)   !C
                END DO
             END IF
             IF(i > nvel(1) .AND. i <= nvel(dim)) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   mu_prev = curY_prev*mu_in(Nspec) 
                   DO ll=1,Nspec-1
                      mu_prev = mu_prev + v_prev(nstp,ll)*mu_in(ll) 
                   END DO
                   int_diag(shift+nstp) = int_diag(shift+nstp) + mu_prev/u_prev(nstp,nden)*d2u_diag(nstp,j)   !C
                END DO
             END IF
             IF(i == nvel(j) ) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   mu_prev = curY_prev*mu_in(Nspec) 
                   DO ll=1,Nspec-1
                      mu_prev = mu_prev + v_prev(nstp,ll)*mu_in(ll) 
                   END DO
                   int_diag(shift+nstp) = int_diag(shift+nstp) + mu_prev/3.0_pr/u_prev(nstp,nden)*d2u_diag(nstp,j)   !C*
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
                  int_diag(shift+nstp) = int_diag(shift+nstp) + kk_prev/u_prev(nstp,nden)/(cp_prev-R_prev)*d2u_diag(nstp,j) !F
                END DO
             END IF
             IF(i >= nspc(1) .AND. i <= nspc(Nspec-1)) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   bD_prev = curY_prev*bD_in(Nspec) 
                   DO ll=1,Nspec-1
                      bD_prev = bD_prev + v_prev(nstp,ll)*bD_in(ll)
                   END DO
                   int_diag(shift+nstp) = int_diag(shift+nstp) + bD_prev*d2u_diag(nstp,j)   !I
                END DO
             END IF
          END IF
       END DO
    END DO
  END SUBROUTINE internal_Drhs_diag_evol

  SUBROUTINE internal_rhs (int_rhs,u_integrated,doBC,addingon)
    IMPLICIT NONE
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_integrated !1D flat version of integrated variables without BC 
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_rhs
    INTEGER, INTENT(IN) :: doBC !if zero do full rhs, if one no x-derivatives 
    INTEGER, INTENT(IN) :: addingon 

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
    REAL (pr), DIMENSION (ng) :: ReU

    zeroFlux = 0
    IF (dozeroFlux .AND. (doBC+addingon)>0) zeroFlux = 1
 
    CALL user_bufferRe (ReU, ng)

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
    IF (splitFBpress .AND. (doBC .eq. 0)) THEN 
       CALL c_diff_fast(p, du(1,:,:), d2u(1,:,:), j_lev, ng, BIASING_BACKWARD+meth, 10, 1, 1, 1)  !dp/dx
       F(:,1,1) = du(1,:,1)
       CALL c_diff_fast(p, du(1,:,:), d2u(1,:,:), j_lev, ng, BIASING_FORWARD +meth, 10, 1, 1, 1)  !dp/dx
       IF (stepsplit) THEN
          d2u(1,:,2) = 1.0_pr
          d2u(1,:,1) = (SIGN(d2u(1,:,2), u_integrated(:,nspc(1))/u_integrated(:,nden) - Y_Xhalf) + 1.0_pr)/2.0_pr
       ELSE
          d2u(1,:,1) = (1.0_pr - SUM(v(:,dim+2:dim+Nspec),DIM=2))/MW_in(Nspec)
          DO i=1,Nspec-1
             d2u(1,:,1) = d2u(1,:,1) + v(:,dim+1+i)/MW_in(i)
          END DO
          d2u(1,:,1)=v(:,dim+2)/MW_in(1)/d2u(1,:,1)  !X
          d2u(1,:,1)=(d2u(1,:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
       END IF
       du(1,:,1) = d2u(1,:,1)*F(:,1,1) + (1.0_pr - d2u(1,:,1))*du(1,:,1)
       shift = (nvel(1)-1)*ng   
       int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng)-du(1,:,1)
    END IF
    !
    !--Form right hand side of Euler Equations
    !
    F(:,:,:) = 0.0_pr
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
    IF (((methpd .ne. 0) .OR. splitFBpress ) .AND. (doBC .eq. 0)) F(:,nvel(1),1) = F(:,nvel(1),1) - p(:)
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
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - ReU(nstp)*mu*( du(i,nstp,j)+du(j,nstp,i) )! rho*u_i*u_j - 2*mu*S_ij/Re  
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr*ReU(nstp)*mu*p(nstp) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, stpi
                F(nstp,neng,j) =  F(nstp,neng,j) - mu*ReU(nstp)*( du(i,nstp,j)+du(j,nstp,i) )*v(nstp,i) ! (e+p)*u_j - u_i*2*mu*S_ij/Re 
             END DO
                             ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr*mu*ReU(nstp)*p(nstp)*v(nstp,j) - ReU(nstp)*kk*du(dim+1,nstp,j)*usej
                                                                                           ! mu(:)/Pra/(gamma-1.0_pr)*du(dim+1,:,j)
             DO l=1,Nspec-1
                F(nstp,neng,j) =  F(nstp,neng,j) - u_integrated(nstp,nden)*cp_in(l)*v(nstp,dim+1)*ReU(nstp)*bD*du(dim+1+l,nstp,j)*usej
             END DO
             F(nstp,neng,j) =  F(nstp,neng,j) + &
                        u_integrated(nstp,nden)*cp_in(Nspec)*v(nstp,dim+1)*ReU(nstp)*bD*SUM(du(dim+2:dim+Nspec,nstp,j))*usej
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - u_integrated(nstp,nden)*ReU(nstp)*bD*du(dim+1+l,nstp,j)*usej
             END DO
          END DO
       END DO
    END IF
    !IF (GRAV .AND. (doBC .eq. 0) ) THEN    
    IF (GRAV) THEN    
      shift = (neng-1)*ng   
      DO j=1,dim
         DO l=1,Nspec-1
            int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng)-v(:,dim+1+l)*u_integrated(:,nvel(j))*gr_in(l+Nspec*(j-1))
         END DO
         int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - (1.0_pr-SUM(v(:,dim+2:dim+Nspec),DIM=2))*u_integrated(:,nvel(j))*gr_in(Nspec+Nspec*(j-1))
      END DO
      IF (hydroerr .AND. (doBC .eq. 0))  int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) + u(:,nher)*u_integrated(:,nvel(1))/u_integrated(:,nden)
    END IF
    DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim+1+Nspec,j), du(1:dim+1+Nspec,:,:), d2u(1:dim+1+Nspec,:,:), j_lev, ng, meth, 10, dim+1+Nspec, 1, dim+1+Nspec) 
                ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+1+Nspec
          shift=(i-1)*ng
          int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - du(i,:,j)  ! -dF_ij/dx_j
       END DO
       !IF (GRAV .AND. (doBC .eq. 0) ) THEN      
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          DO l=1,Nspec-1
             int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))*u_integrated(:,nspc(l))
          END DO
          int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) - &
                        gr_in(Nspec+Nspec*(j-1))*(u_integrated(:,nden)-SUM(u_integrated(:,nspc(1):nspc(Nspec-1)),DIM=2))
          IF (hydroerr .AND. j==1 .AND. (doBC .eq. 0))  int_rhs(shift+1:shift+ng) = int_rhs(shift+1:shift+ng) + u(:,nher)
       END IF
    END DO

  END SUBROUTINE internal_rhs

  SUBROUTINE internal_Drhs (int_Drhs, u_p, u_prev, meth,doBC,addingon)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_Drhs
    INTEGER, INTENT(IN) :: doBC !if zero do full rhs, if one no x-derivatives 
    INTEGER, INTENT(IN) :: addingon 

    INTEGER :: i, j, l, ie, shift, nstp, stpi, stpj, zeroFlux
    REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: du, d2u
    !
    ! User defined variables
    !
    REAL (pr), ALLOCATABLE, DIMENSION (:,:,:) :: F
    REAL (pr), ALLOCATABLE, DIMENSION (:,:) :: v, v_prev ! velocity components + temperature
    REAL (pr) :: mu, R, kk, cp, bD, mu_prev, R_prev, kk_prev, cp_prev, bD_prev,curY,curY_prev, usej
    REAL (pr), ALLOCATABLE, DIMENSION (:) :: p, p_prev
    REAL (pr), DIMENSION (ng) :: ReU

    CALL user_bufferRe (ReU, ng)

    ALLOCATE(du(MAX(ne,dim+Nspec),ng,dim),d2u(MAX(ne,dim+Nspec),ng,dim))
    ALLOCATE(F(ng,n_integrated,dim))
    ALLOCATE(v(ng,dim+Nspec),v_prev(ng,dim+Nspec))
    ALLOCATE(p(ng),p_prev(ng))

    zeroFlux = 0
    IF (dozeroFlux .AND. (doBC+addingon)>0) zeroFlux = 1

    int_Drhs = 0.0_pr
    DO l=1,Nspec-1
       v_prev(:,dim+1+l) = u_prev(:,nspc(l))/u_prev(:,nden)
       v(:,dim+1+l) = u_p(:,nspc(l))/u_prev(:,nden) - u_prev(:,nspc(l))*u_p(:,nden)/u_prev(:,nden)**2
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
       p(nstp) = ( (u_prev(nstp,neng)-0.5_pr*SUM(u_prev(nstp,nvel(1):nvel(dim))**2)/u_prev(nstp,nden))*(cp_prev*R-cp*R_prev)/(cp_prev-R_prev)**2 +  &
                (u_p(nstp,neng)+0.5_pr*SUM(u_prev(nstp,nvel(1):nvel(dim))**2)/u_prev(nstp,nden)**2*u_p(nstp,nden) -  &
                 SUM(u_prev(nstp,nvel(1):nvel(dim))*u_p(nstp,nvel(1):nvel(dim)))/u_prev(nstp,nden) ) /  &
                (cp_prev/R_prev-1.0_pr) )
       v_prev(nstp,dim+1) = p_prev(nstp)/R_prev/u_prev(nstp,nden)!Temperature
       v(nstp,dim+1) = 1.0_pr/R_prev/u_prev(nstp,nden)*(p(nstp)-p_prev(nstp)*(R/R_prev+u_p(nstp,nden)/u_prev(nstp,nden)))!Temperature
    END DO
    IF ((methpd .ne. 0) .AND. (doBC .eq. 0)) THEN 
       CALL c_diff_fast(p, du(1,:,:), d2u(1,:,:), j_lev, ng, 2*methpd+meth, 10, 1, 1, 1)  !dp/dx done using methpd 
       shift = (nvel(1)-1)*ng   
       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-du(1,:,1)
    END IF
    IF (splitFBpress .AND. (doBC .eq. 0)) THEN 
       CALL c_diff_fast(p, du(1,:,:), d2u(1,:,:), j_lev, ng, BIASING_BACKWARD+meth, 10, 1, 1, 1)  !dp/dx
       F(:,1,1) = du(1,:,1)
       CALL c_diff_fast(p, du(1,:,:), d2u(1,:,:), j_lev, ng, BIASING_FORWARD +meth, 10, 1, 1, 1)  !dp/dx
       IF (stepsplit) THEN
          d2u(1,:,2) = 1.0_pr
          d2u(1,:,1) = (SIGN(d2u(1,:,2), u_prev(:,nspc(1))/u_prev(:,nden) - Y_Xhalf) + 1.0_pr)/2.0_pr
       ELSE
          d2u(1,:,1) = (1.0_pr - SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))/MW_in(Nspec)
          DO i=1,Nspec-1
             d2u(1,:,1) = d2u(1,:,1) + v_prev(:,dim+1+i)/MW_in(i)
          END DO
          d2u(1,:,1)=v_prev(:,dim+2)/MW_in(1)/d2u(1,:,1)  !X
          d2u(1,:,1)=(d2u(1,:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
       END IF
       du(1,:,1) = d2u(1,:,1)*F(:,1,1) + (1.0_pr - d2u(1,:,1))*du(1,:,1)
       shift = (nvel(1)-1)*ng   
       int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-du(1,:,1)
    END IF
    !
    !--Form right hand side of Euler Equations
    !
    F(:,:,:) = 0.0_pr
    DO j = 1+doBC, dim
       F(:,nden,j) = F(:,nden,j) + u_p(:,nvel(j)) ! rho*u_j
       DO i = 1, dim ! (rho*u_i*u_j)'
          F(:,nvel(i),j) = F(:,nvel(i),j) - u_prev(:,nvel(i))*u_prev(:,nvel(j))/u_prev(:,nden)**2*u_p(:,nden) +(u_p(:,nvel(i))*u_prev(:,nvel(j))+u_prev(:,nvel(i))*u_p(:,nvel(j)))/u_prev(:,nden)
       END DO
       F(:,nvel(j),j) = F(:,nvel(j),j) + p(:) ! (rho*u_i^2)'+p'
       F(:,neng,j) = F(:,neng,j) + ( u_p(:,neng) + p(:) )*u_prev(:,nvel(j))/u_prev(:,nden) & ! ((e+p)*u_j)'
                    + ( u_prev(:,neng) + p_prev(:) )*(u_p(:,nvel(j))/u_prev(:,nden)-u_prev(:,nvel(j))/u_prev(:,nden)**2*u_p(:,nden) )
       DO l=1,Nspec-1
          F(:,nspc(l),j) = F(:,nspc(l),j) + v(:,dim+1+l)*u_prev(:,nvel(j))+v_prev(:,dim+1+l)*u_p(:,nvel(j))
       END DO
    END DO
    IF (((methpd .ne. 0) .OR. splitFBpress) .AND. (doBC .eq. 0)) F(:,nvel(1),1) = F(:,nvel(1),1) - p(:)
    !
    !-- Form right hand side of Navier-Stokes Equations
    !
    IF(NS) THEN 
       DO i = 1, dim
          v_prev(:,i) = u_prev(:,nvel(i)) / u_prev(:,nden) ! u_i
          v(:,i) = u_p(:,nvel(i)) / u_prev(:,nden) - u_prev(:,nvel(i)) / u_prev(:,nden)**2 * u_p(:,nden) ! u'_i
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
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu_prev*ReU(nstp)*(du(i,nstp,j)+du(j,nstp,i))!mu_prev(:)*( du(i,:,j)+du(j,:,i) )! rho*u_i*u_j - 2*mu*S_ij/Re   
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr*(mu_prev*ReU(nstp)*p(nstp)) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, stpi
                F(nstp,neng,j) =  F(nstp,neng,j) - mu_prev*ReU(nstp)*(du(i,nstp,j)+du(j,nstp,i))*v_prev(nstp,i)!  
             END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr*mu_prev*ReU(nstp)*p(nstp)*v_prev(nstp,j) - ReU(nstp)*kk_prev*du(dim+1,nstp,j)*usej
             DO l=1,Nspec-1 
                F(nstp,neng,j) =  F(nstp,neng,j) - ReU(nstp)*bD_prev*u_prev(nstp,nden)*du(dim+1+l,nstp,j)*cp_in(l)*v_prev(nstp,dim+1)*usej
             END DO
             F(nstp,neng,j) =  F(nstp,neng,j) + ReU(nstp)*bD_prev*u_prev(nstp,nden)*SUM(du(dim+2:dim+Nspec,nstp,j))*cp_in(Nspec)*v_prev(nstp,dim+1)*usej
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - ReU(nstp)*bd_prev*u_prev(nstp,nden)*du(dim+1+l,nstp,j)*usej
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
                F(nstp,nvel(i),j) = F(nstp,nvel(i),j) - mu*ReU(nstp)*( du(i,nstp,j)+du(j,nstp,i) )! rho*u_i*u_j - 2*mu'*S_ij/Re  
             END DO
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + 2.0_pr/3.0_pr*mu*ReU(nstp)*p(nstp) ! rho*u_i*u_j - tau_ij/Re  [ tau_ij = 2*mu'*( S_ij - 2/3*S_kk*delta_ij ) ] 
             DO i = 1, stpi
                F(nstp,neng,j) =  F(nstp,neng,j) - ( du(i,nstp,j)+du(j,nstp,i) )*ReU(nstp)*(mu_prev*v(nstp,i)+mu*v_prev(nstp,i)) 
             END DO
                          ! (e+p)*u_j - u_i*tau_ij/Re - q_j/Re/Pra [ q_j = mu dT/dx_j ]
             F(nstp,neng,j) =  F(nstp,neng,j) + 2.0_pr/3.0_pr*p(nstp)*ReU(nstp)*(mu_prev*v(nstp,j)+mu*v_prev(nstp,j)) - ReU(nstp)*kk*du(dim+1,nstp,j)*usej
             DO l=1,Nspec-1
                F(nstp,neng,j) =  F(nstp,neng,j) - cp_in(l)*du(dim+1+l,nstp,j)* &
                            (u_prev(nstp,nden)*v_prev(nstp,dim+1)*ReU(nstp)*bD+u_prev(nstp,nden)*v(nstp,dim+1)*ReU(nstp)*bD_prev+u_p(nstp,nden)*v_prev(nstp,dim+1)*ReU(nstp)*bD_prev)*usej
             END DO 
             F(nstp,neng,j) =  F(nstp,neng,j) + cp_in(Nspec)*SUM(du(dim+2:dim+Nspec,nstp,j))* &
                            (u_p(nstp,nden)*v_prev(nstp,dim+1)*ReU(nstp)*bD_prev+u_prev(nstp,nden)*v(nstp,dim+1)*ReU(nstp)*bD_prev+u_prev(nstp,nden)*v_prev(nstp,dim+1)*ReU(nstp)*bD)*usej
             DO l=1,Nspec-1
                F(nstp,nspc(l),j) =  F(nstp,nspc(l),j) - du(dim+1+l,nstp,j)*(u_prev(nstp,nden)*ReU(nstp)*bD+u_p(nstp,nden)*ReU(nstp)*bD_prev)*usej
             END DO 
          END DO
       END DO
    END IF
   
   !IF (GRAV .AND. (doBC .eq. 0) ) THEN
   IF (GRAV) THEN
      shift = (neng-1)*ng
      DO j=1,dim
         DO l=1,Nspec-1
            int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-gr_in(l+Nspec*(j-1))*(v_prev(:,dim+1+l)*u_p(:,nvel(j))+v(:,dim+1+l)*u_prev(:,nvel(j)))
         END DO
         int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng)-gr_in(Nspec+Nspec*(j-1))*  &
                        ((1.0_pr-SUM(v_prev(:,dim+2:dim+Nspec),DIM=2))*u_p(:,nvel(j))-SUM(v(:,dim+2:dim+Nspec),DIM=2)*u_prev(:,nvel(j)))
      END DO
      IF (hydroerr .AND. (doBC .eq. 0))  int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) + u(:,nher)*( u_p(:,nvel(1))/u_prev(:,nden) - u_prev(:,nvel(1))/u_prev(:,nden)**2*u_p(:,nden)  )
   END IF
   DO j = 1, dim
       CALL c_diff_fast(F(:,1:dim+1+Nspec,j), du(1:dim+1+Nspec,:,:), d2u(1:dim+1+Nspec,:,:), j_lev, ng, meth, 10, dim+1+Nspec, 1, dim+1+Nspec) ! du(i,:,k)=dF_ij/dx_k
       DO i = 1, dim+Nspec+1
          shift=(i-1)*ng
          int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - du(i,:,j)  ! -dF_ij/dx_j
       END DO
       !IF (GRAV .AND. (doBC .eq. 0) ) THEN      
       IF (GRAV) THEN      
          shift = (nvel(j)-1)*ng
          DO l=1,Nspec-1        
             int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(l+Nspec*(j-1))*u_p(:,nspc(l))
          END DO
          int_Drhs(shift+1:shift+ng) = int_Drhs(shift+1:shift+ng) - gr_in(Nspec+Nspec*(j-1))*(u_p(:,nden)-SUM(u_p(:,nspc(1):nspc(Nspec-1)),DIM=2))
       END IF
    END DO
    DEALLOCATE(du,d2u)
    DEALLOCATE(F)
    DEALLOCATE(v,v_prev)
    DEALLOCATE(p,p_prev)
  END SUBROUTINE internal_Drhs

  SUBROUTINE internal_Drhs_diag (int_diag,u_prev,meth,doBC,addingon)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne), INTENT(INOUT) :: int_diag
    REAL (pr), DIMENSION (ng,ne), INTENT(IN) :: u_prev
    INTEGER, INTENT(IN) :: doBC !if zero do full rhs, if one no x-derivatives 
    INTEGER, INTENT(IN) :: addingon 

    INTEGER :: i, j, l, ll, ie, shift, nstp, zeroFlux
    REAL (pr), DIMENSION (ng,dim) :: du_diag, d2u_diag
    REAL (pr), DIMENSION (Nspec-1,ng,dim) :: du, d2u
!
! User defined variables
!
    REAL (pr), DIMENSION (ng,n_integrated,dim) :: F
    REAL (pr), DIMENSION (ng, Nspec-1) :: v_prev
    REAL (pr) :: mu_prev, R_prev, kk_prev, cp_prev, bD_prev, curY_prev, usej
    REAL (pr), DIMENSION (ng) :: ReU

    CALL user_bufferRe (ReU, ng)

    zeroFlux = 0
    IF (dozeroFlux .AND. (doBC+addingon)>0) zeroFlux = 1

    int_diag = 0.0_pr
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
    IF (splitFBpress .AND. (doBC .eq. 0)) THEN 
       CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, BIASING_BACKWARD+meth, BIASING_BACKWARD+meth, 10) 
       F(:,1,1) = du_diag(:,1)
       CALL c_diff_diag(du_diag, d2u_diag, j_lev, ng, BIASING_BACKWARD+meth, BIASING_BACKWARD+meth, 10)   
       IF (stepsplit) THEN
          d2u_diag(:,2) = 1.0_pr
          d2u_diag(:,1) = (SIGN(d2u_diag(:,2), u_prev(:,nspc(1))/u_prev(:,nden) - Y_Xhalf) + 1.0_pr)/2.0_pr
       ELSE
          d2u_diag(:,1) = (1.0_pr - SUM(v_prev(:,1:Nspec-1),DIM=2))/MW_in(Nspec)
          DO i=1,Nspec-1
             d2u_diag(:,1) = d2u_diag(:,1) + v_prev(:,i)/MW_in(i)
          END DO
          d2u_diag(:,1)=v_prev(:,1)/MW_in(1)/d2u_diag(:,1)  !X
          d2u_diag(:,1)=(d2u_diag(:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
       END IF
       du_diag(:,1) = d2u_diag(:,1)*F(:,1,1) + (1.0_pr - d2u_diag(:,1))*du_diag(:,1)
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
    F(:,:,:) = 0.0_pr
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
          IF (((methpd .ne. 0) .OR. splitFBpress ) .AND. (j .eq. 1) .AND. (doBC .eq. 0)) THEN
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + u_prev(nstp,nvel(j))/u_prev(nstp,nden) 
          ELSE
             F(nstp,nvel(j),j) = F(nstp,nvel(j),j) + u_prev(nstp,nvel(j))/u_prev(nstp,nden)*(1.0_pr-R_prev/(cp_prev-R_prev)) 
                                       ! REPLACED...+ u_prev(nstp,j+1)/u_prev(nstp,1) - u_prev(nstp,j+1)/u_prev(nstp,1)/(cp_prev/R_prev-1.0_pr) 
                                       ! (rho*u_i^2)'+p', first term from convective when i=j    A*,B
          END IF
          F(nstp,neng,j) = F(nstp,neng,j) + cp_prev/(cp_prev-R_prev)*u_prev(nstp,nvel(j))/u_prev(nstp,nden) 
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
                F(nstp,neng,j) =  F(nstp,neng,j) - ReU(nstp)*bD_prev*du(l,nstp,j)*(cp_in(l)/(cp_prev-R_prev))*usej  
             END DO 
             F(nstp,neng,j) =  F(nstp,neng,j) + ReU(nstp)*bD_prev*SUM(du(1:Nspec-1,nstp,j))*(cp_in(Nspec)/(cp_prev-R_prev))*usej  !G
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
                   int_diag(shift+nstp) = int_diag(shift+nstp) + mu_prev*ReU(nstp)/u_prev(nstp,nden)*d2u_diag(nstp,j)   !C
                END DO
             END IF
             IF(i > nvel(1) .AND. i <= nvel(dim)) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   mu_prev = curY_prev*mu_in(Nspec) 
                   DO ll=1,Nspec-1
                      mu_prev = mu_prev + v_prev(nstp,ll)*mu_in(ll) 
                   END DO
                   int_diag(shift+nstp) = int_diag(shift+nstp) + mu_prev*ReU(nstp)/u_prev(nstp,nden)*d2u_diag(nstp,j)*usej   !C
                END DO
             END IF
             IF(i == nvel(j) ) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   mu_prev = curY_prev*mu_in(Nspec) 
                   DO ll=1,Nspec-1
                      mu_prev = mu_prev + v_prev(nstp,ll)*mu_in(ll) 
                   END DO
                   int_diag(shift+nstp) = int_diag(shift+nstp) + mu_prev*ReU(nstp)/3.0_pr/u_prev(nstp,nden)*d2u_diag(nstp,j)   !C*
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
                  int_diag(shift+nstp) = int_diag(shift+nstp) + ReU(nstp)*kk_prev/u_prev(nstp,nden)/(cp_prev-R_prev)*d2u_diag(nstp,j)*usej  !F
                END DO
             END IF
             IF(i >= nspc(1) .AND. i <= nspc(Nspec-1)) THEN
                DO nstp=1,ng
                   curY_prev = (1.0_pr-SUM(v_prev(nstp,1:Nspec-1)))
                   bD_prev = curY_prev*bD_in(Nspec) 
                   DO ll=1,Nspec-1
                      bD_prev = bD_prev + v_prev(nstp,ll)*bD_in(ll)
                   END DO
                   int_diag(shift+nstp) = int_diag(shift+nstp) + ReU(nstp)*bD_prev*d2u_diag(nstp,j)*usej   !I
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
    !REAL (pr), DIMENSION (ng,dim+Nspec+2) :: myu_loc

    CALL internal_rhs(user_rhs,u_integrated,0,0)
    !CALL internal_rhs_evol(user_rhs,u_integrated)

    !CALL meanP (myu_loc,ng,dim+Nspec+2)
    !myu_loc(:,1:ne) = u_integrated(:,1:ne) - myu_loc(:,1:ne)
    !myu_loc(:,1:ne) = u_integrated(:,1:ne) 
    !IF (evolBC .AND. LODIit) CALL user_evolutionary_LODI_BC_rhs (user_rhs, myu_loc, ne, ng, j_lev, meth)
    !IF (evolBC .AND. LODIslipit) CALL user_evolutionary_LODIslip_BC_rhs (user_rhs, myu_loc, ne, ng, j_lev, meth)
    !IF (evolBC .AND. NOT(LODIit .OR. LODIslipit)) CALL user_evolutionary_liu_BC_rhs (user_rhs, myu_loc, ne, ng, j_lev, meth)
    !IF (cnvtBC) CALL user_convectzone_BC_rhs (user_rhs, myu_loc, ne, ng, j_lev, meth)
    !IF (buffBC) CALL user_bufferzone_BC_rhs (user_rhs, myu_loc, ne, ng, j_lev, meth)

    IF (evolBC .AND. LODIit==1) CALL user_evolutionary_LODI_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
    IF (evolBC .AND. LODIit==2) CALL user_evolutionary_LODIslip_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
    IF (evolBC .AND. LODIit==3) CALL user_evolutionary_LODI_addon_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
    IF (evolBC .AND. LODIit==4) CALL user_evolutionary_liu_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
    IF (cnvtBC) CALL user_convectzone_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
    IF (buffBC) CALL user_bufferzone_BC_rhs (user_rhs, u_integrated, ne, ng, j_lev, meth)
  END FUNCTION user_rhs

  FUNCTION user_Drhs (u_p, u_prev, meth)
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: meth
    REAL (pr), DIMENSION (ng,ne) :: u_p, u_prev
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs
    !REAL (pr), DIMENSION (ng,dim+Nspec+2) :: myu_loc

    CALL internal_Drhs(user_Drhs,u_p,u_prev,meth,0,0)
    !CALL internal_Drhs_evol(user_Drhs,u,u_prev,meth)

    !CALL meanP (myu_loc,ng,dim+Nspec+2)
    !myu_loc(:,1:ne) = u_prev(:,1:ne) - myu_loc(:,1:ne)
    !myu_loc(:,1:ne) = u_prev(:,1:ne)
    !IF (evolBC .AND. LODIit) CALL user_evolutionary_LODI_BC_Drhs (user_Drhs, u, myu_loc, ne, ng, j_lev, meth)
    !IF (evolBC .AND. LODIslipit) CALL user_evolutionary_LODIslip_BC_Drhs (user_Drhs, u, myu_loc, ne, ng, j_lev, meth)
    !IF (evolBC .AND. NOT(LODIit .OR. LODIslipit)) CALL user_evolutionary_liu_BC_Drhs (user_Drhs, u, myu_loc, ne, ng, j_lev, meth)
    !IF (cnvtBC) CALL user_convectzone_BC_Drhs (user_Drhs, u, myu_loc, ne, ng, j_lev, meth)
    !IF (buffBC) CALL user_bufferzone_BC_Drhs (user_Drhs, u, myu_loc, ne, ng, j_lev, meth)

    IF (evolBC .AND. LODIit==1)  CALL user_evolutionary_LODI_BC_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, meth)
    IF (evolBC .AND. LODIit==2)  CALL user_evolutionary_LODIslip_BC_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, meth)
    IF (evolBC .AND. LODIit==3)  CALL user_evolutionary_LODI_addon_BC_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, meth)
    IF (evolBC .AND. LODIit==4)  CALL user_evolutionary_liu_BC_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, meth)
    IF (cnvtBC) CALL user_convectzone_BC_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, meth)
    IF (buffBC) CALL user_bufferzone_BC_Drhs (user_Drhs, u_p, u_prev, ne, ng, j_lev, meth)
  END FUNCTION user_Drhs

  FUNCTION user_Drhs_diag (meth)
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: meth
    REAL (pr), DIMENSION (ng*ne) :: user_Drhs_diag
    REAL (pr), DIMENSION (ng,ne) :: u_prev
    INTEGER :: ie, shift
    !REAL (pr), DIMENSION (ng,dim+Nspec+2) :: myu_loc

    DO ie = 1, ne
       shift=(ie-1)*ng
       u_prev(1:ng,ie) = u_prev_timestep(shift+1:shift+ng)
    END DO
    CALL internal_Drhs_diag(user_Drhs_diag,u_prev,meth,0,0)
    !CALL internal_Drhs_diag_evol(user_Drhs_diag,u_prev,meth)

    !CALL meanP (myu_loc,ng,dim+Nspec+2)
    !myu_loc(:,1:ne) = u_prev(:,1:ne) - myu_loc(:,1:ne)
    !myu_loc(:,1:ne) = u_prev(:,1:ne)
    !IF (evolBC .AND. LODIit) CALL user_evolutionary_LODI_BC_Drhs_diag (user_Drhs_diag, myu_loc, ne, ng, j_lev, meth)
    !IF (evolBC .AND. LODIslipit) CALL user_evolutionary_LODIslip_BC_Drhs_diag (user_Drhs_diag, myu_loc, ne, ng, j_lev, meth)
    !IF (evolBC .AND. NOT(LODIit .OR. LODIslipit)) CALL user_evolutionary_liu_BC_Drhs_diag (user_Drhs_diag, myu_loc, ne, ng, j_lev, meth)
    !IF (cnvtBC) CALL user_convectzone_BC_Drhs_diag (user_Drhs_diag, myu_loc, ne, ng, j_lev, meth)
    !IF (buffBC) CALL user_bufferzone_BC_Drhs_diag (user_Drhs_diag, myu_loc, ne, ng, j_lev, meth)

    IF (evolBC .AND. LODIit==1) CALL user_evolutionary_LODI_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, meth)
    IF (evolBC .AND. LODIit==2) CALL user_evolutionary_LODIslip_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, meth)
    IF (evolBC .AND. LODIit==3) CALL user_evolutionary_LODI_addon_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, meth)
    IF (evolBC .AND. LODIit==4) CALL user_evolutionary_liu_BC_Drhs_diag (user_Drhs_diag, u_prev, ne, ng, j_lev, meth)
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
  SUBROUTINE user_stats_old ( u ,j_mn, startup_flag)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: j_mn 
    INTEGER , INTENT (IN) :: startup_flag
    INTEGER :: i, minzloc, mynwlt_global
    REAL (pr) :: minzdiff, zdiff, Xval, layerwidth

          minzdiff=-Lxyz(1)
          DO i=1,nwlt
             zdiff = x(i,1)
             IF (zdiff > minzdiff) THEN 
                Xval = u(i,nspc(1))/MW_in(1)/(  SUM(u(i,nspc(1):nspc(Nspec-1))/MW_in(1:Nspec-1)) +  (  1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))))/MW_in(Nspec) )
                IF (Xval<(1.0_pr-layerthresh)*(1.0_pr-peakchange)+layerthresh*peakchange) minzdiff=zdiff
             END IF   
          END DO
          layertop = minzdiff
          CALL parallel_global_sum (REALMAXVAL=layertop)
          minzdiff=Lxyz(1)
          DO i=1,nwlt
             zdiff = x(i,1)
             IF (zdiff < minzdiff) THEN
                Xval = u(i,nspc(1))/MW_in(1)/(  SUM(u(i,nspc(1):nspc(Nspec-1))/MW_in(1:Nspec-1)) +  (  1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1))))/MW_in(Nspec) ) 
                IF (Xval>layerthresh*(1.0_pr-peakchange)+(1.0_pr-layerthresh)*(peakchange)) minzdiff=zdiff
             END IF   
          END DO
          layerbot = minzdiff
          CALL parallel_global_sum (REALMINVAL=layerbot)

          layerwidth=layertop-layerbot
          mynwlt_global = nwlt
          CALL parallel_global_sum (INTEGER=mynwlt_global)

    ! output at processor 0 only
    IF (par_rank.EQ.0) THEN
       OPEN(unit=55,file=TRIM(stat_filebase)//"_LST.txt",position="append")
       IF (startup_flag == 0) THEN  !Make the number of writes the same here as below
          WRITE(55,*) nold
          DO i=2,myndt
             WRITE(55,*) 0.0_pr
          END DO
       END IF
       DO i=1,myndt
          IF (i==1) WRITE(55,*) t
          IF (i==2) WRITE(55,*) REAL(nwlt_global,pr)
          IF (i==3) WRITE(55,*) REAL(nwlt_global,pr)/PRODUCT(REAL(mxyz(1:dim)*2**(j_mx-1),pr))
          IF (i==4) WRITE(55,*) timer_val(2)
          IF (i==5) WRITE(55,*) layertop
          IF (i==6) WRITE(55,*) layerbot
          IF (i==7) WRITE(55,*) layerwidth
       END DO
       CLOSE(55)
    END IF

  END SUBROUTINE user_stats_old

  SUBROUTINE user_stats ( u ,j_mn, startup_flag)
    IMPLICIT NONE
    REAL (pr), DIMENSION (nwlt,1:n_var), INTENT (IN) :: u
    INTEGER , INTENT (IN) :: j_mn 
    INTEGER , INTENT (IN) :: startup_flag
    INTEGER :: i, minzloc, mynwlt_global
    REAL (pr) :: minzdiff, zdiff, Xval, layerwidth, Xtopg, Xbotg, Xdelta
    REAL (pr), DIMENSION(nwlt) :: Xvals, zdiffs, zdiffsm
    REAL (pr), DIMENSION(dim,nwlt) :: h_arr
    REAL (pr), DIMENSION(1,nwlt,dim) :: du, d2u    
    INTEGER, PARAMETER :: meth=1

          CALL get_all_local_h (h_arr)

          Xtopg = (1.0_pr-layerthresh)*(1.0_pr-peakchange)+layerthresh*peakchange
          Xbotg = layerthresh*(1.0_pr-peakchange)+(1.0_pr-layerthresh)*peakchange
          
          Xdelta = 0.1_pr
          
          Xvals(:) = ( u(:,nden) - SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2) ) / MW_in(Nspec)
          DO i=1,Nspec-1
             Xvals(:) = Xvals(:) + u(:,nspc(i))/MW_in(i)
          END DO
          Xvals(:) = u(:,nspc(1))/MW_in(1)/Xvals(:)
          Xvals(:) = (Xvals(:)-Xtopg)/((Xvals(:)-Xtopg)**2 + Xdelta**2)
          CALL c_diff_fast(Xvals(:), du(1,:,:), d2u(1,:,:), j_lev, nwlt, meth, 11, 1, 1, 1) 
          zdiffs(:) =   du(1,:,1)**2 - 2.0_pr*Xvals(:)*d2u(1,:,1)
          DO i=1,nwlt
             IF (ABS(d2u(1,i,1)) .lt. 1.0e-12_pr) THEN
                IF (ABS(du(1,i,1)) .lt. 1.0e-12_pr) THEN
                   zdiffs(i) = -Lxyz(1)
                ELSE
                   zdiffs(i) = x(i,1)-Xvals(i)/du(1,i,1)
                END IF
             ELSEIF (zdiffs(i) .ge. 0.0_pr)  THEN
                IF (ABS(du(1,i,1)) .lt. 1.0e-12_pr) THEN
                   zdiffs(i) = Lxyz(1)
                ELSE
                   zdiffsm(i) =  (-du(1,i,1)-SQRT(zdiffs(i)))/d2u(1,i,1) + Xvals(i)/du(1,i,1)
                   zdiffs(i)  =  (-du(1,i,1)+SQRT(zdiffs(i)))/d2u(1,i,1) + Xvals(i)/du(1,i,1)
                   IF (ABS(zdiffsm(i)) < ABS(zdiffs(i))) THEN
                      zdiffs(i) = zdiffsm(i)+x(i,1) - Xvals(i)/du(1,i,1)
                   ELSE
                      zdiffs(i) = zdiffs(i)+x(i,1) - Xvals(i)/du(1,i,1)
                   END IF
                END IF
             ELSE
                zdiffs(i) = -Lxyz(1)
             END IF
             IF (MAX(ABS(zdiffs(i)-x(i,1)), ABS(zdiffs(i)-layertop)/2.0_pr )>h_arr(1,i)) zdiffs(i) = -Lxyz(1)
          END DO          
          layertop = MAXVAL(zdiffs(:))
          CALL parallel_global_sum (REALMAXVAL=layertop)

          Xvals(:) = ( u(:,nden) - SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2) ) / MW_in(Nspec)
          DO i=1,Nspec-1
             Xvals(:) = Xvals(:) + u(:,nspc(i))/MW_in(i)
          END DO
          Xvals(:) = u(:,nspc(1))/MW_in(1)/Xvals(:)
          Xvals(:) = (Xvals(:)-Xbotg)/((Xvals(:)-Xbotg)**2 + Xdelta**2)
          CALL c_diff_fast(Xvals(:), du(1,:,:), d2u(1,:,:), j_lev, nwlt, meth, 11, 1, 1, 1) 
          zdiffs(:) =   du(1,:,1)**2 - 2.0_pr*Xvals(:)*d2u(1,:,1)
          DO i=1,nwlt
             IF (ABS(d2u(1,i,1)) .lt. 1.0e-12_pr) THEN
                IF (ABS(du(1,i,1)) .lt. 1.0e-12_pr) THEN
                   zdiffs(i) = Lxyz(1)
                ELSE
                   zdiffs(i) = x(i,1)-Xvals(i)/du(1,i,1)
                END IF
             ELSEIF (zdiffs(i) .ge. 0.0_pr)  THEN
                IF (ABS(du(1,i,1)) .lt. 1.0e-12_pr) THEN
                   zdiffs(i) = Lxyz(1)
                ELSE
                   zdiffsm(i) =  (-du(1,i,1)-SQRT(zdiffs(i)))/d2u(1,i,1) + Xvals(i)/du(1,i,1)
                   zdiffs(i)  =  (-du(1,i,1)+SQRT(zdiffs(i)))/d2u(1,i,1) + Xvals(i)/du(1,i,1)
                   IF (ABS(zdiffsm(i)) < ABS(zdiffs(i))) THEN
                      zdiffs(i) = zdiffsm(i)+x(i,1) - Xvals(i)/du(1,i,1)
                   ELSE
                      zdiffs(i) = zdiffs(i)+x(i,1) - Xvals(i)/du(1,i,1)
                   END IF
                END IF
             ELSE
                zdiffs(i) = Lxyz(1)
             END IF
             IF (MAX(ABS(zdiffs(i)-x(i,1)), ABS(zdiffs(i)-layerbot)/2.0_pr )>h_arr(1,i)) zdiffs(i) = Lxyz(1)
          END DO          
          layerbot = MINVAL(zdiffs(:))
          CALL parallel_global_sum (REALMINVAL=layerbot)

          layerwidth=layertop-layerbot
          mynwlt_global = nwlt
          CALL parallel_global_sum (INTEGER=mynwlt_global)

    ! output at processor 0 only
    IF (par_rank.EQ.0) THEN
       OPEN(unit=55,file=TRIM(stat_filebase)//"_LST.txt",position="append")
       IF (startup_flag == 0) THEN  !Make the number of writes the same here as below
          WRITE(55,*) nold
          DO i=2,myndt
             WRITE(55,*) 0.0_pr
          END DO
       END IF
       DO i=1,myndt
          IF (i==1) WRITE(55,*) t
          IF (i==2) WRITE(55,*) REAL(nwlt_global,pr)
          IF (i==3) WRITE(55,*) REAL(nwlt_global,pr)/PRODUCT(REAL(mxyz(1:dim)*2**(j_mx-1),pr))
          IF (i==4) WRITE(55,*) timer_val(2)
          IF (i==5) WRITE(55,*) layertop
          IF (i==6) WRITE(55,*) layerbot
          IF (i==7) WRITE(55,*) layerwidth
       END DO
       CLOSE(55)
    END IF
!PRINT *, 'LST', layertop, layerbot, layerwidth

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
    INTEGER :: i
    REAL(pr) :: nd_assym_high, nd_assym_bnd_high, nd2_assym_high, nd2_assym_bnd_high, nd_assym_low, nd_assym_bnd_low, nd2_assym_low, nd2_assym_bnd_low
    CHARACTER(LEN=64)::stat_filebase_temp
    CHARACTER(LEN=8):: numstrng
    INTEGER :: myiter
    LOGICAL :: checkit 

    call input_real ('Re',Re,'stop',' Re: Reynolds Number')
    call input_real ('Rebnd',Rebnd,'stop',' Rebnd: Reynolds Number on boundaries')
    call input_real ('Pra',Pra,'stop',' Pra: Prandtl Number')
    call input_real ('Sc',Sc,'stop',' Sc: Schmidt Number')
    call input_real ('Fr',Fr,'stop',' Fr: Froude Number')
    call input_real ('Ma',Ma,'stop',' Ma: Mach Number')
    call input_integer ('Nspec',Nspec,'stop','  Nspec: Number of species')
    call input_integer ('methpd',methpd,'stop','  methpd: meth for taking pressure derivative in time')
    call input_integer ('methpdic',methpdic,'stop','  methpdic: meth for taking IC pressure derivative')
    call input_integer ('mykry',mykry,'stop','  mykry: kry for gmres in IC')
    call input_integer ('mylen',mylen,'stop','  mylen: len for BiCGSTAB in IC')
    call input_integer ('BCver',BCver,'stop','  BCver: version for BC')
    call input_integer ('ICver',ICver,'stop','  ICver: version for IC')
    call input_integer ('ptsacross',ptsacross,'stop', '  ptsacross: number of points across interface')
    call input_integer ('j_ptsacross',j_ptsacross,'stop', '  j_ptsacross: level used for computing delta')
    call input_integer ('limitj_pts', limitj_pts,'stop',  '  limitj_pts: 0 to use input, 1 to use MIN(input, j_mx-1), 2 to use MIN(input, j_mx), 3 to use MIN(j_lev_init)')
    call input_integer ('minpts',minpts,'stop', '  minpts: minimum number of points across interface at j_lev')
    call input_integer ('Linsdu',Linsdu,'stop', 'Linsdu: 1 for du, 2 for FB, 3 for Central')
    call input_integer ('LODIit',LODIit,'stop', 'LODIit: 1 for LODI, 2 for LODIslip, 3 for LODIaddon, 4 for LODIlui')
  
    ALLOCATE(gr_in(1:Nspec*dim))  
    ALLOCATE(bD_in(1:Nspec))
    ALLOCATE(mu_in(1:Nspec))
    ALLOCATE(kk_in(1:Nspec))
    ALLOCATE(cp_in(1:Nspec))
    ALLOCATE(MW_in(1:Nspec))
    ALLOCATE(gamm(1:Nspec))
    ALLOCATE(ks(1:dim-1))
    ALLOCATE(pureX(1:Nspec), pureY(1:Nspec), pureR(1:Nspec), pureg(1:Nspec), puregamma(1:Nspec), YR(1:Nspec))

    call input_real ('At',At,'stop',' At: Atwood Number')
    call input_real_vector ('gamm',gamm(1:Nspec),Nspec,'stop',' gamm: cp/(cp-R)')
    call input_real ('peakchange',peakchange,'stop',' peakchange: how far offset to put peaks')
    call input_real ('Amp_in',Amp_in,'stop', 'Amp_in: initial amplitude for sine wave')
    call input_real ('icerfdelta',icerfdelta,'stop', 'icerfdelta: delta to be used in IC inside DERF')
    call input_real ('ictanhdelta',ictanhdelta,'stop', 'ictanhdelta: delta to be used in IC inside TANH')
    call input_real ('alphcoef',alphcoef,'stop', 'alphcoef: alph=alphcoef/kmax')
    call input_real ('Dfac',Dfac,'stop', 'Dfac: fraction to apply to diffusion dt in IC')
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
    call input_real ('layerthresh',layerthresh,'stop', 'layerthresh: threshold for layer width calculation')
    call input_real ('Lczn',Lczn,'stop', 'Lcoordzn: length of coord_zone on one side')
    call input_real ('tfacczn',tfacczn,'stop', 'tfacczn: factor multiply by time for coord_zone time=L/min(c)*tfac, set <0 for no czn modification')
    call input_real ('itfacczn',itfacczn,'stop', 'itfacczn: factor multiply by initial time for coord_zone itime=Lczn/min(c)*tfac, set <0 to set itime=0')
    call input_real ('cuttopat',cuttopat,'stop', 'cuttopat: location to cut solution for hydropic-FB/BB for heavy fluid')
    call input_real ('cutbotat',cutbotat,'stop', 'cutbotat: location to cut solution for hydropic-FB/BB for light fluid')
    call input_real ('waitrat',waitrat,'stop', 'waitrat: fraction to wait beyond acoustic speed travel time')

    call input_logical ('GRAV',GRAV,'stop', 'GRAV: T to include body force terms, F to ingore them')
    call input_logical ('adaptAt',adaptAt,'stop', 'adaptAt: T to modify At to get effectivie At = input At due to peakchange')
    call input_logical ('AmpisInt',AmpisInt,'stop', 'AmpisInt: T Amp_in= Interface Amp, F Amp_in= Vel Amp')
    call input_logical ('useerf',useerf,'stop', 'useerf: T to use ERF to smooth IC, F to use TANH')
    call input_logical ('pertuseerf',pertuseerf,'stop', 'pertuseerf: T to use ERF to smooth IC perturbation, F to use TANH')
    call input_logical ('doicdiff',doicdiff,'stop', 'doicdiff: T to diffuse IC, F to use ERF or TANH')
    call input_logical ('pertdoicdiff',pertdoicdiff,'stop', 'pertdoicdiff: T to diffuse IC perturbation, F to use ERF or TANH')
    call input_logical ('diffalldir',diffalldir,'stop', 'diffalldir: T to diffuse IC in all directions, F to do just in x')
    call input_logical ('pertdiffalldir',pertdiffalldir,'stop', 'pertdiffalldir: T to diffuse IC perturbation in all directions, F to do just in x')
    call input_logical ('stepic',stepic,'stop', 'stepic: T to use step interface for IC, F to smooth')
    call input_logical ('pertstepic',pertstepic,'stop', 'pertstepic: T to use step interface for IC perturbation, F to smooth')
    call input_logical ('pertuseX',pertuseX,'stop', 'pertuseX: T to use X distribution to smooth perturbation for IC')
    call input_logical ('pertuseY',pertuseY,'stop', 'pertuseY: T to use Y distribution to smooth perturbation for IC')
    call input_logical ('hydropic',hydropic,'stop', 'hydropic: T to use elliptic solver -my_hydropress- to solve dp/dz=-rho*g IC')
    call input_logical ('hydroln',hydroln,'stop', 'hydroln: T solve for ln[p] in elliptic solver -my_hydropress-')
    call input_logical ('useLins',useLins,'stop', 'useLins: T do use Linsolve, F to use gmres')
    call input_logical ('shiftp',shiftp,'stop', 'shiftp: T to shift p')
    call input_logical ('compdelta',compdelta,'stop', 'compdelta: T to calculate delta to get ptsacross, F to use input delta')
    call input_logical ('usedellen',usedellen,'stop', 'usedellen: T to use dellen for ptsacross, F to use ptsacross')
    call input_logical ('useminpts',useminpts,'stop', 'useminpts: T to use minpts')
    call input_logical ('evolBC',evolBC,'stop', 'evolBC: T to use evolutionary BCs, F to use algebraic BCs')
    call input_logical ('buffBC',buffBC,'stop', 'buffBC: T to use buff zone damping BCs (Brinkman), F to use algebraic BCs')
    call input_logical ('polybuff',polybuff,'stop', 'polybuff: T to use polynomials for buff zone BCs,  F to use tanh')
    call input_logical ('cnvtBC',cnvtBC,'stop', 'cnvtBC: T to use convection zone BCs (Freund), F to use algebraic BCs')
    call input_logical ('polyconv',polyconv,'stop', 'polyconv: T to use polynomials for conv zone BCs,  F to use tanh')
    call input_logical ('usewall',usewall,'stop', 'usewall: T to use wall values for buff BC,  F to use edge of buffer zone')
    call input_logical ('modwallvals',modwallvals,'stop', 'modwallvals: T to modify wall values inside buffer')
    call input_logical ('pertchar',pertchar,'stop', 'pertchar: T to do characteristics on perturbed p and rho')
    call input_logical ('pertcnvt',pertcnvt,'stop', 'pertcnvt: T to do convection zone with perturbed p and rho')
    call input_logical ('lvlbuff',lvlbuff,'stop', 'lvlbuff: T to use local values in buff BC, F to use boundary points')
    call input_logical ('dozeroFlux',dozeroFlux,'stop', 'dozeroFlux: T to set dtau_i1/dx_1 (i.ne.1)=dq_1/dx_1=dY/dx_1=0 for evolBC')
    call input_logical ('pBrink',pBrink,'stop', 'pBrink: T to do Brinkman buffer only on pressure')
    call input_logical ('PLpinf',PLpinf,'stop', 'PLpinf: T to do Poinsot Lele P_inf Brinkman term with LODI')
    call input_logical ('savebuoys',savebuoys,'stop', 'savebuoys: if T adds and saves dPdx and -(dPdx + rho*g)')
    call input_logical ('hydroerr',hydroerr,'stop', 'hydroerr: saves error in background hydrostatic dPdx + rho*g')
    call input_logical ('same_filename',same_filename,'stop', 'logical: T use filegen for stat_filebase')
    call input_logical ('erase_old',erase_old,'stop', 'logical: T write over existing stat_filebase')
    call input_logical ('domean',domean,'stop', 'domean: T do scales based on perturbation from hydrostatic, creates extra variables for interpolation')
    call input_logical ('cuttop',cuttop,'stop', 'cuttop: to cut solution for hydropic-FB/BB for heavy fluid')
    call input_logical ('cutbot',cutbot,'stop', 'cutbot: to cut solution for hydropic-FB/BB for light fluid')
    call input_logical ('splitFBpress',splitFBpress,'stop', 'splitFBpress: to split derivs for pressure dp/dx FB/BB light/heavy')
    call input_logical ('stepsplit',stepsplit,'stop', 'stepsplit: T to do Heaviside split, F to use X')
    call input_logical ('hydropfullit',hydropfullit,'stop', 'hydropfullit: T do solve for P0 using full smoothed Y solution')
    call input_logical ('buffRe',buffRe,'stop', 'buffRe: T to change Reynolds number near boundaries')
    call input_logical ('buffRewait',buffRewait,'stop', 'buffRewait: T to wait until acoustic waves reach boundaries to do buffRe')

    !4extra - these 8 input definitions - MUST ALSO ADD TO .inp 
    call input_logical ('adaptMagVort',adaptMagVort,'stop','adaptMagVort: Adapt on the magnitude of vorticity')
    call input_logical ('adaptComVort',adaptComVort,'stop','adaptComVort: Adapt on the components of vorticity')
    call input_logical ('adaptMagVel',adaptMagVel,'stop','adaptMagVel: Adapt on the magnitude of velocity')
    call input_logical ('adaptNormS',adaptNormS,'stop', 'adaptNormS: Adapt on the L2 of Sij')
    call input_logical ('saveMagVort',saveMagVort,'stop', 'saveMagVort: if T adds and saves magnitude of vorticity')
    call input_logical ('saveComVort',saveComVort,'stop', 'saveComVort: if T adds and saves components of vorticity')
    call input_logical ('saveMagVel',saveMagVel,'stop','saveMagVel: if T adds and saves magnitude of velocity')
    call input_logical ('saveNormS',saveNormS,'stop', 'saveNormS: if T adds and saves magnitude of strain rate')
 
    call input_string ('stat_filebase',stat_filebase,'stop', 'base filename for statfiles')

    IF (NOT(buffBC)) modwallvals=.FALSE.

    dobuffRe = buffRe
    IF (buffRewait) dobuffRe = .FALSE.
 
    IF (evolBC) BCver=-1    
    IF (evolBC .AND. LODIit==2) BCver=-100
    IF (evolBC) cnvtBC=.FALSE.
    IF (cnvtBC) BCver=-1
    IF (buffBC) BCver=-1

    Ypert=.FALSE.
    perturbIC=.FALSE.
    ppert=.FALSE.
    rhopert=.FALSE.
    upert=.FALSE.
    IF (ICver==2 .OR. ICver==4) Ypert=.TRUE.
    IF (ICver==2) rhopert=.TRUE.
    IF (ICver==3 .OR. ICver==4) perturbIC=.TRUE.
    IF (ICver==4) ppert=.TRUE.
    IF (ICver==3) upert=.TRUE.

    IF (adaptAt) THEN
       IF (par_rank.EQ.0) PRINT *, 'Effective (Input) Atwood number: ', At
       At=At*(1.0_pr/(1.0_pr-2.0_pr*peakchange))
       IF (par_rank.EQ.0) PRINT *, 'Applied Atwood number: ', At
    ELSE
       IF (par_rank.EQ.0) PRINT *, 'Applied (Input) Atwood number: ', At
       IF (par_rank.EQ.0) PRINT *, 'Effective Atwood number: ', At*(1.0_pr-2.0_pr*peakchange)
    END IF

    gr_in(:) = 0.0_pr  !g's by species, then dimension
    IF (GRAV) gr_in(1:Nspec) = 1.0_pr
    !IF (NOT(GRAV)) Fr=1.0e+10_pr
    gr_in(:) = gr_in(:)/Fr**2

    MW_in(1) = 1.0_pr+At
    MW_in(2) = 1.0_pr-At
    YR(1) = MW_in(1) / SUM(MW_in(:))
    YR(Nspec) = 1.0_pr - SUM(YR(1:Nspec-1))
    cp_in(:) = 1.0_pr/MW_in(:)*gamm(:)/(gamm(:)-1.0_pr)
    gammR = SUM(cp_in(:)*YR(:))/( SUM(cp_in(:)*YR(:))-SUM(YR(:)/MW_in(:)) )
    mu_in(:) = 1.0_pr/Re
    kk_in(:) = 1.0_pr/Re/Pra*gammR/(gammR-1.0_pr)
    bD_in(:) = 1.0_pr/Re/Sc

    Tconst = 1.0/Ma**2
    Pint = 1.0/Ma**2
!    pBcoef=pBsig*(1.0_pr-Ma**2)
    pBcoef=pBsig

!    **************** Predefine maximum assymetry allowed ***********************************
    CALL set_max_assymetry   ! from wlt_vars module
    
    nd_assym_high        = 0!n_diff+1 !MAX(0,n_diff)!0 !1 !  Nd_assym_high                                     %
    nd_assym_bnd_high    = 2!n_diff+1 !MAX(1,n_diff)!1 !1 !  Nd_assym_bnd_high                                 %
    nd2_assym_high       = 0!n_diff+2 !MAX(0,n_diff)   !1 !  Nd2_assym_high                                    %
    nd2_assym_bnd_high   = 2!n_diff+2 !MAX(2,n_diff)   !1 !  Nd2_assym_bnd_high                                %
    nd_assym_low         = 0 !2*n_diff +3 !0 !  Nd_assym_low                                      %
    nd_assym_bnd_low     = 2 !2*n_diff +3 !1 !  Nd_assym_bnd_low                                  %
    nd2_assym_low        = 0 !2*n_diff +3 !0 !  Nd2_assym_low                                     %
    nd2_assym_bnd_low    = 2 !2*n_diff +3 !2 !  Nd2_assym_bnd_low                                 %
!    **********************************************************************************
    
    nd_assym =     (/nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high,nd_assym_low,nd_assym_high/)
    nd_assym_bnd = (/nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high,nd_assym_bnd_low,nd_assym_bnd_high/) 
    nd2_assym =    (/nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high,nd_assym_low,nd2_assym_high/)
    nd2_assym_bnd =(/nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high,nd2_assym_bnd_low,nd2_assym_bnd_high/) 
    
   !    DO i = 0, n_trnsf_type !0 - regular, 1 - inernal
   !       n_assym_prdct(:,i)     = 0!1*MAX(2*n_prdct,n_prdct)!0 !  N_assym_prdct for regualr wavelet transform       %
   !       n_assym_prdct_bnd(:,i) = 1!1*MAX(2*n_prdct,n_prdct)!1 !  N_assym_prdct_bnd for regualr wavelet transform   %
   !       n_assym_updt(:,i)      = 0!MAX(0*n_updt, n_updt)!0 !  N_assym_updt for regualr wavelet transform        %
   !       n_assym_updt_bnd(:,i)  = 0!MAX(0*n_updt, n_updt)!1 !  N_assym_updt_bnd for regualr wavelet transform    %
   !    END DO

    IF (same_filename) THEN
       stat_filebase='stats/'//file_gen(1:LEN_TRIM(file_gen)-1)
    END IF
   IF (par_rank.EQ.0) THEN
    IF (erase_old) THEN
       INQUIRE(FILE=TRIM(stat_filebase)//"_LST.txt",EXIST=checkit)
       IF (checkit) THEN
          PRINT *, 'REPLACING OLD STAT FILES:', TRIM(stat_filebase)
       END IF
    ELSE
       checkit=.TRUE.
       myiter=0
       stat_filebase_temp=stat_filebase
       DO WHILE (checkit)
          INQUIRE(FILE=TRIM(stat_filebase)//"_LST.txt",EXIST=checkit)
          IF (checkit) THEN
             myiter=myiter+1
             PRINT *, 'FILE ALREADY EXISTS:  ',TRIM(stat_filebase)//"_LST.txt" 
             WRITE (numstrng,'(I8)') myiter
             stat_filebase=TRIM(stat_filebase_temp)//ADJUSTL(TRIM(numstrng))
             PRINT *, 'USING:  ',TRIM(stat_filebase)//"_LST.txt"
          END IF
       END DO
       PRINT *, 'FINAL STAT BASE FILENAME:  ', TRIM(stat_filebase)
    END IF
    IF (NOT(IC_restart)) THEN
       OPEN(unit=55,file=TRIM(stat_filebase)//"_LST.txt")
       WRITE(55,*) myndt
       CLOSE(55)
    END IF
   END IF

     IF (NOT(ALLOCATED(lams))) ALLOCATE(lams(1:dim-1))
     IF (NOT(ALLOCATED(Lxyz))) ALLOCATE(Lxyz(1:dim))

     IF (NOT(ALLOCATED(Y0top))) ALLOCATE(Y0top(1:Nspec))
     IF (NOT(ALLOCATED(Y0bot))) ALLOCATE(Y0bot(1:Nspec))
     IF (NOT(ALLOCATED(rhoYtopBC))) ALLOCATE(rhoYtopBC(1:Nspec-1))
     IF (NOT(ALLOCATED(rhoYbotBC))) ALLOCATE(rhoYbotBC(1:Nspec-1))
     IF (NOT(ALLOCATED(rhoYtop))) ALLOCATE(rhoYtop(1:Nspec-1))
     IF (NOT(ALLOCATED(rhoYbot))) ALLOCATE(rhoYbot(1:Nspec-1))

     pi=4.0_pr*DATAN(1.0_pr)
     Lxyz(1:dim)=xyzlimits(2,1:dim)-xyzlimits(1,1:dim)
     lams(1:dim-1)=ks(1:dim-1)*2.0_pr*pi/Lxyz(2:dim)
     lammag=DSQRT(SUM(lams(1:dim-1)**2))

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
          IF (par_rank.EQ.0) PRINT *, 'For iter=',iter,' delta=',curdel,' pts=',curpts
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
    INTEGER :: l, i, j, myiter
    REAL (pr), DIMENSION(1,nwlt,dim) :: du, d2u    
    REAL (pr), DIMENSION(nwlt,2) :: meanfields    
    REAL (pr) :: iterdiff, initdiff, curtau, fofn, deln, delnold, delfofn
    INTEGER, PARAMETER :: meth=1

    DO i=1,nwlt
       cp = (1.0_pr - SUM(u(i,nspc(1):nspc(Nspec-1)))   /u(i,nden)   )*cp_in(Nspec)
       R  = (1.0_pr - SUM(u(i,nspc(1):nspc(Nspec-1)))   /u(i,nden)   )/MW_in(Nspec)
       DO l=1,Nspec-1
          cp = cp+u(i,nspc(l))   /u(i,nden)   *cp_in(l) !specific heat
          R  = R +u(i,nspc(l))   /u(i,nden)   /MW_in(l) !gas constant
       END DO
       ! IF u cons:  u(i,nprs) = (u(i,neng)-0.5_pr*SUM(u(i,nvel(1):nvel(dim))**2)*u(i,nden))/(cp/R-1.0_pr)! pressure
       u(i,nprs) = (u(i,neng)-0.5_pr*SUM(u(i,nvel(1):nvel(dim))**2)/u(i,nden))/(cp/R-1.0_pr)! pressure
    END DO
    IF (savebuoys) THEN
       IF (splitFBpress) THEN
          CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nwlt, BIASING_BACKWARD+meth, 10, 1, 1, 1)  !dp/dx
          u(:,nboy) = du(1,:,1)
          CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nwlt, BIASING_FORWARD+meth, 10, 1, 1, 1)  !dp/dx
          IF (stepsplit) THEN
             d2u(1,:,2) = 1.0_pr
             d2u(1,:,1) = (SIGN(d2u(1,:,2), u(:,nspc(1))      /u(:,nden)     - Y_Xhalf) + 1.0_pr)/2.0_pr
          ELSE
             d2u(1,:,1) = (1.0_pr - SUM(u(:,nspc(1):nspc(Nspec-1)),DIM=2)   /u(:,nden)   )/MW_in(Nspec)
             DO i=1,Nspec-1
                d2u(1,:,1) = d2u(1,:,1) + u(:,nspc(i))   /u(:,nden)   /MW_in(i)
             END DO
             d2u(1,:,1)=u(:,nspc(1))   /u(:,nden)   /MW_in(1)/d2u(1,:,1)  !X
             d2u(1,:,1)=(d2u(1,:,1)-peakchange)/(1.0_pr-2.0_pr*peakchange)  !X undoing peak change
          END IF
          u(:,nboy) = d2u(1,:,1)*u(:,nboy) + (1.0_pr - d2u(1,:,1))*du(1,:,1)
          u(:,ndpx) = u(:,nboy)/u(:,nprs)
          DO i=1,nwlt
             mygr=gr_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))   /u(i,nden)   ) 
             DO j=1,Nspec-1
                mygr=mygr+gr_in(j)*u(i,nspc(j))   /u(i,nden)   
             END DO
             u(i,nboy) =  u(i,nboy) + mygr*u(i,nden)
          END DO
       ELSE
          CALL c_diff_fast(u(:,nprs), du(1,:,:), d2u(1,:,:), j_lev, nwlt, 2*methpd+meth, 10, 1, 1, 1)  !dp/dx
          u(:,ndpx) = du(1,:,1)/u(:,nprs)
          DO i=1,nwlt
             mygr=gr_in(Nspec)*(1.0_pr-SUM(u(i,nspc(1):nspc(Nspec-1)))   /u(i,nden)   ) 
             DO j=1,Nspec-1
                mygr=mygr+gr_in(j)*u(i,nspc(j))   /u(i,nden)   
             END DO
             u(i,nboy) = du(1,i,1) + mygr*u(i,nden)  !*u(i,nden)
          END DO
       END IF
    END IF
    IF( adaptMagVort .OR. saveMagVort .OR. adaptComVort .OR. saveComVort .OR. adaptMagVel .OR. saveMagVel .OR. adaptNormS .OR. saveNormS) THEN
       DO i=1,dim
          ! IF u cons:  du(1,:,i) = u(:,nvel(i))
          du(1,:,i) = u(:,nvel(i))/u(:,nden)
       END DO
       CALL bonusvars(du(1,:,:))  !4extra - call it
    END IF

       IF (modczn) THEN
          IF (t>tczn) THEN
             modczn=.FALSE.
             xyzzone(1,1) = czn_min
             xyzzone(2,1) = czn_max            
            IF (par_rank.EQ.0) THEN
             PRINT *, '*****************************************************'
             PRINT *, 'FINALIZING TEMPORARY COORD_ZONE'
             PRINT *, 'COORD_ZONE OUTSIDE OF x=[',xyzzone(1,1),',',xyzzone(2,1),']'
             PRINT *, 'TIME: ', t
             PRINT *, 'STOPPING TIME FOR COORD_ZONE: ', tczn
             PRINT *, '*****************************************************'
            END IF
          END IF
       ELSE  
          IF (tfacczn>0.0_pr .AND. itfacczn>0.0_pr .AND. t>itczn) THEN
             itczn=t_end*10.0_pr
             czn_min = xyzzone(1,1)
             czn_max = xyzzone(2,1)
             xyzzone(1,1) = -Lczn
             xyzzone(2,1) =  Lczn
             cczn = MINVAL(SQRT(gamm/MW_in*Tconst))
             tczn = MAXVAL(ABS(xyzlimits(:,1)))/cczn*tfacczn
            IF (par_rank.EQ.0) THEN
             PRINT *, '*****************************************************'
             PRINT *, 'APPLYING TEMPORARY COORD_ZONE'
             PRINT *, 'COORD_ZONE OUTSIDE OF x=[',-Lczn,',',Lczn,']'
             PRINT *, 'MINIMUM WAVE SPEED: ', cczn
             PRINT *, 'MAXIMUM DISTANCE: ', MAXVAL(ABS(xyzlimits(:,1)))
             PRINT *, 'TIME: ', t
             PRINT *, 'STARTING TIME FOR COORD_ZONE: ', itczn
             PRINT *, 'TIME SAFETY FACTOR: ', tfacczn
             PRINT *, 'STOPPING TIME FOR COORD_ZONE: ', tczn
             PRINT *, '*****************************************************'
            END IF
             IF (t<tczn) THEN
                modczn = .TRUE.
             ELSE
                IF (par_rank.EQ.0) PRINT *, '!!!TOO LATE TO START COORD_ZONE: t>tczn!!!'
             END IF
          END IF  
       END IF

       IF (buffRe .AND. buffRewait) THEN
          IF ( (t>xyzlimits(1,1)/c0(2)*(1.0_pr+waitrat)) .AND. (t>xyzlimits(2,1)/c0(1)*(1.0_pr+waitrat)) ) dobuffRe = .TRUE.
       END IF

  END SUBROUTINE user_additional_vars

  SUBROUTINE user_additional_vars_cons( t_local, flag )
    IMPLICIT NONE
    REAL (pr), INTENT (IN) ::  t_local
    INTEGER , INTENT(IN) :: flag ! 0- called during adaption to IC, 1 called during main integration loop
    REAL (pr) :: cp, R, mygr, cmax, uval
    INTEGER :: l, i, j, myiter
    REAL (pr), DIMENSION(1,nwlt,dim) :: du, d2u    
    REAL (pr), DIMENSION(nwlt,2) :: meanfields    
    REAL (pr) :: iterdiff, initdiff, curtau, fofn, deln, delnold, delfofn
    INTEGER, PARAMETER :: meth=1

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
       CALL c_diff_fast(LOG(u(:,nprs)), du(1,:,:), d2u(1,:,:), j_lev, nwlt, 2*methpd+meth, 10, 1, 1, 1)  !dp/dx
       u(:,ndpx) = du(1,:,1)
       DO i=1,nwlt
          mygr=0.0_pr
          DO j=1,Nspec-1
             mygr=mygr+gr_in(j)*u(i,nspc(j))
          END DO
          mygr=mygr+gr_in(Nspec)*(u(i,nden)-SUM(u(i,nspc(1):nspc(Nspec-1)))) 
          u(i,nboy) = -u(i,ndpx) - mygr
       END DO
    END IF
    IF( adaptMagVort .OR. saveMagVort .OR. adaptComVort .OR. saveComVort .OR. adaptMagVel .OR. saveMagVel .OR. adaptNormS .OR. saveNormS) THEN
       DO i=1,dim
          du(1,:,i) = u(:,nvel(i))/u(:,nden)
       END DO
       CALL bonusvars(du(1,:,:))  !4extra - call it
    END IF

       IF (modczn) THEN
          IF (t>tczn) THEN
             modczn=.FALSE.
             xyzzone(1,1) = czn_min
             xyzzone(2,1) = czn_max            
            IF (par_rank.EQ.0) THEN
             PRINT *, '*****************************************************'
             PRINT *, 'FINALIZING TEMPORARY COORD_ZONE'
             PRINT *, 'COORD_ZONE OUTSIDE OF x=[',xyzzone(1,1),',',xyzzone(2,1),']'
             PRINT *, 'TIME: ', t
             PRINT *, 'STOPPING TIME FOR COORD_ZONE: ', tczn
             PRINT *, '*****************************************************'
            END IF
          END IF
       ELSE  
          IF (tfacczn>0.0_pr .AND. itfacczn>0.0_pr .AND. t>itczn) THEN
             itczn=t_end*10.0_pr
             czn_min = xyzzone(1,1)
             czn_max = xyzzone(2,1)
             xyzzone(1,1) = -Lczn
             xyzzone(2,1) =  Lczn
             cczn = MINVAL(SQRT(gamm/MW_in*Tconst))
             tczn = MAXVAL(ABS(xyzlimits(:,1)))/cczn*tfacczn
            IF (par_rank.EQ.0) THEN
             PRINT *, '*****************************************************'
             PRINT *, 'APPLYING TEMPORARY COORD_ZONE'
             PRINT *, 'COORD_ZONE OUTSIDE OF x=[',-Lczn,',',Lczn,']'
             PRINT *, 'MINIMUM WAVE SPEED: ', cczn
             PRINT *, 'MAXIMUM DISTANCE: ', MAXVAL(ABS(xyzlimits(:,1)))
             PRINT *, 'TIME: ', t
             PRINT *, 'STARTING TIME FOR COORD_ZONE: ', itczn
             PRINT *, 'TIME SAFETY FACTOR: ', tfacczn
             PRINT *, 'STOPPING TIME FOR COORD_ZONE: ', tczn
             PRINT *, '*****************************************************'
            END IF
             IF (t<tczn) THEN
                modczn = .TRUE.
             ELSE
                IF (par_rank.EQ.0) PRINT *, '!!!TOO LATE TO START COORD_ZONE: t>tczn!!!'
             END IF
          END IF  
       END IF

  END SUBROUTINE user_additional_vars_cons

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
          IF ( adaptMagVort .OR. saveMagVort )  u(:,nmvt) = DSQRT(tmp(:,1)**2.0_pr + tmp(:,2)**2.0_pr + tmp(:,3)**2.0_pr )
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
    INTEGER :: i, ie, ie_index, tmpint
    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL  ,save :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN
       !IF (par_rank.EQ.0) PRINT *,'Use user_scales() <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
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
                scl(ie)=DSQRT(scl(ie)/REAL(tmpint,pr))
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                scl(ie)= SUM( (u_loc(1:nlocal,ie_index)-mean(ie))**2*dA )
                CALL parallel_global_sum(REAL=scl(ie))
                scl(ie)=DSQRT(scl(ie)/sumdA_global)
             ELSE
                PRINT *, 'Error in Scales(), Unknown Scale_Meth type: ', Scale_Meth
                PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
                PRINT *, 'Exiting ...'
                stop
             END IF
             
        !     IF (par_rank.EQ.0) THEN
        !        WRITE (6,'("Scaling before taking vector(1:dim) magnitude")')
        !        WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
        !             ie, scl(ie), scaleCoeff(ie)
        !     END IF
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
          scl(nvel(1):nvel(dim)) = DSQRT(tmp)
       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
          tmp = SUM( scl(nvel(1):nvel(dim))**2 ) !now velocity vector length, rather than individual component
          CALL parallel_global_sum(REAL=tmp)
          scl(nvel(1):nvel(dim)) = DSQRT(tmp)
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
       !      IF (par_rank.EQ.0) THEN
       !         WRITE (6,'("Scaling on vector(1:dim) magnitude")')
       !         WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
       !              ie, scl(ie), scaleCoeff(ie)
       !         WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
       !      END IF
          END IF
       END DO
       
       scl_old = scl !save scl for this time step
       startup_init = .FALSE.
    END IF

  END SUBROUTINE user_scales

  SUBROUTINE user_scales_cons(flag,use_default, u_loc, nlocal, ne_local, l_n_var_adapt , l_n_var_adapt_index, &
       scl, scl_fltwt) !add
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: flag ! 0 during initial adaptation, then 1 during time advancement
    LOGICAL , INTENT(INOUT) :: use_default
    INTEGER, INTENT (IN) :: nlocal, ne_local
    REAL (pr), DIMENSION (1:nlocal,1:ne_local), INTENT (IN) :: u_loc
    REAL (pr), DIMENSION (1:nlocal,1:ne_local) :: myu_loc
    LOGICAL , INTENT (IN) :: l_n_var_adapt(ne_local)
    INTEGER , INTENT (IN) :: l_n_var_adapt_index(1:ne_local)
    REAL (pr), DIMENSION (1:ne_local), INTENT (INOUT) :: scl
    REAL (pr), DIMENSION (1:ne_local) :: mean
    REAL (pr) ,  INTENT(IN) ::scl_fltwt !weight for temporal filter on scl
    REAL (pr) :: floor, tmp,tmpmax,tmpmin,tmpsum
    INTEGER :: i, ie, ie_index, tmpint
    REAL (pr) ,save, ALLOCATABLE, DIMENSION (:) :: scl_old
    LOGICAL  ,save :: startup_init = .TRUE.

    !
    ! Ignore the output of this routine and use default scales routine
    !
    use_default = .FALSE. 

    IF( .NOT. use_default ) THEN
       myu_loc = u_loc
       DO i=1,Nspec-1
          myu_loc(:,nspc(i)) = myu_loc(:,nspc(i))*myu_loc(:,nden)
       END DO
       !CALL meanP (myu_loc(:,:),nlocal,ne_local)
       !myu_loc = u_loc-myu_loc
       !DO i=1,Nspec-1
       !   myu_loc(:,nspc(i)) = myu_loc(:,nspc(i))*myu_loc(:,nden)
       !END DO

       IF (par_rank.EQ.0) PRINT *,'Use user_scales() <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<'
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
                   tmpmax=MAXVAL ( myu_loc(1:nlocal,ie_index) )
                   tmpmin=MINVAL ( myu_loc(1:nlocal,ie_index) )
                   CALL parallel_global_sum(REALMAXVAL=tmpmax)
                   CALL parallel_global_sum(REALMINVAL=tmpmin)
                   mean(ie)= 0.5_pr*(tmpmax-tmpmin)
                ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                   tmpsum=SUM( myu_loc(1:nlocal,ie_index) )
                   tmpint=nlocal
                   CALL parallel_global_sum(REAL=tmpsum)
                   CALL parallel_global_sum(INTEGER=tmpint)
                   mean(ie)= tmpsum/REAL(tmpint,pr)
                ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                   tmpsum=SUM( myu_loc(1:nlocal,ie_index)*dA )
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
                scl(ie)= MAXVAL ( ABS( myu_loc(1:nlocal,ie_index) - mean(ie) ) )
                CALL parallel_global_sum( REALMAXVAL=scl(ie) )
             ELSE IF ( Scale_Meth == 2 ) THEN ! Use L2 scale
                scl(ie)= SUM( (myu_loc(1:nlocal,ie_index)-mean(ie))**2 )
                tmpint=nlocal
                CALL parallel_global_sum( REAL=scl(ie) )
                CALL parallel_global_sum(INTEGER=tmpint)
                scl(ie)=DSQRT(scl(ie)/REAL(tmpint,pr))
             ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
                scl(ie)= SUM( (myu_loc(1:nlocal,ie_index)-mean(ie))**2*dA )
                CALL parallel_global_sum(REAL=scl(ie))
                scl(ie)=DSQRT(scl(ie)/sumdA_global)
             ELSE
                PRINT *, 'Error in Scales(), Unknown Scale_Meth type: ', Scale_Meth
                PRINT *, 'Known Scale_Meth types: 1 = Linf scale, 2 = L2 scale '
                PRINT *, 'Exiting ...'
                stop
             END IF
             
             IF (par_rank.EQ.0) THEN
                WRITE (6,'("Scaling before taking vector(1:dim) magnitude")')
                WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                     ie, scl(ie), scaleCoeff(ie)
             END IF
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
          scl(nvel(1):nvel(dim)) = DSQRT(tmp)
       ELSE IF ( Scale_Meth == 3 ) THEN ! Use L2 scale using dA
          tmp = SUM( scl(nvel(1):nvel(dim))**2 ) !now velocity vector length, rather than individual component
          CALL parallel_global_sum(REAL=tmp)
          scl(nvel(1):nvel(dim)) = DSQRT(tmp)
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
             IF (par_rank.EQ.0) THEN
                WRITE (6,'("Scaling on vector(1:dim) magnitude")')
                WRITE (6,'("Scale factor eqn", I4 ," = ", es11.4 ," scalecoeff = ",es11.4 )') &
                     ie, scl(ie), scaleCoeff(ie)
                WRITE (6,'("(before filtering = ",es11.4,")" )') tmp
             END IF
          END IF
       END DO
       
       scl_old = scl !save scl for this time step
       startup_init = .FALSE.
    END IF

  END SUBROUTINE user_scales_cons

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
     myYcfl(1:Nspec-1)=ulocal(nstp,nspc(1):nspc(Nspec-1))     /ulocal(nstp,nden) 
     myYcfl(Nspec)=1.0_pr-SUM(myYcfl(1:Nspec-1))
     DO l=1,Nspec
        cp = cp + myYcfl(l)*cp_in(l)
        R = R + myYcfl(l)/MW_in(l)
     END DO
     gam = cp/(cp-R)
     ! IF u cons:  c(nstp) = DSQRT(gam*(gam-1.0_pr)*(ulocal(nstp,neng)-0.5_pr*SUM(ulocal(nstp,nvel(1):nvel(dim))**2)*ulocal(nstp,nden))/ulocal(nstp,nden))! spd of snd = sqrt(gamma p/rho)
     c(nstp) = SQRT(gam*(gam-1.0_pr)*(ulocal(nstp,neng)-0.5_pr*SUM(ulocal(nstp,nvel(1):nvel(dim))**2)/ulocal(nstp,nden))/ulocal(nstp,nden))! spd of snd = sqrt(gamma p/rho)
  END DO

  DO i = 1, nwlt
     ! IF u cons:  cfl(1:dim) = ( ABS(ulocal(i,nvel(1):nvel(dim)))+c(i) ) * dt/h_arr(1:dim,i)
     cfl(1:dim) = ( ABS(ulocal(i,nvel(1):nvel(dim))/ulocal(i,nden))+c(i) ) * dt/h_arr(1:dim,i)
     cfl_out = MAX (cfl_out, MAXVAL(cfl))
  END DO
  CALL parallel_global_sum(REALMAXVAL=cfl_out)

  DO i = 1, nwlt
     ! IF u cons:  maxMa = MIN(MAX( SQRT(SUM( ulocal(i,nvel(1):nvel(dim))**2))/c(i) , maxMa),1.0_pr)
     ! maxMa = MIN(MAX( SQRT(SUM( (ulocal(i,nvel(1):nvel(dim))/ulocal(i,nden))**2))/c(i) , maxMa),1.0_pr)
     maxMa = MAX( SQRT(SUM( (ulocal(i,nvel(1):nvel(dim))/ulocal(i,nden))**2))/c(i) , maxMa)
  END DO
  CALL parallel_global_sum(REALMAXVAL=maxMa)
    IF (par_rank.EQ.0) PRINT *, 'max Ma = ', maxMa
    IF (par_rank.EQ.0) PRINT *, 'CFL = ', cfl_out

     maxMa = MIN(maxMa,1.0_pr)
END SUBROUTINE user_cal_cfl

SUBROUTINE user_cal_cfl_cons (use_default, ulocal, cfl_out)
  USE precision
  USE sizes
  USE pde
  IMPLICIT NONE
  LOGICAL , INTENT(INOUT) :: use_default
  REAL (pr),                                INTENT (INOUT) :: cfl_out
  REAL (pr), DIMENSION (nwlt,n_integrated), INTENT (IN)    :: ulocal
  REAL (pr), DIMENSION (nwlt,n_integrated)    :: myulocal

  INTEGER                    :: i
  REAL (pr)                  :: flor
  REAL (pr), DIMENSION (dim) :: cfl
  REAL (pr), DIMENSION(dim,nwlt) :: h_arr
  REAL (pr) :: cp, R, myYcfl(Nspec), gam, c(nwlt)
  INTEGER :: l, nstp
  use_default = .FALSE.

  myulocal(:,:) = ulocal(:,:)
    DO i=1,Nspec-1
       myulocal(:,nspc(i)) = myulocal(:,nspc(i))*myulocal(:,nden)
    END DO
  IF (domean) myulocal(:,:) = ulocal(:,:) + u(:,nmen(1):nmen(n_integrated))

  flor = 1e-12_pr
  cfl_out = flor

  CALL get_all_local_h (h_arr)

  DO nstp=1,nwlt
     cp=0.0_pr
     R=0.0_pr
     myYcfl(1:Nspec-1)=myulocal(nstp,nspc(1):nspc(Nspec-1))/myulocal(nstp,nden)
     myYcfl(Nspec)=1.0_pr-SUM(myYcfl(1:Nspec-1))
     DO l=1,Nspec
        cp = cp + myYcfl(l)*cp_in(l)
        R = R + myYcfl(l)/MW_in(l)
     END DO
     gam = cp/(cp-R)
     c(nstp) = DSQRT(gam*(gam-1.0_pr)*(myulocal(nstp,neng)-0.5_pr*SUM(myulocal(nstp,nvel(1):nvel(dim))**2)/myulocal(nstp,nden))/myulocal(nstp,nden))! spd of snd = sqrt(gamma p/rho)
  END DO

  DO i = 1, nwlt
     cfl(1:dim) = ( ABS(myulocal(i,nvel(1):nvel(dim))/myulocal(i,nden))+c(i) ) * dt/h_arr(1:dim,i)
     cfl_out = MAX (cfl_out, MAXVAL(cfl))
  END DO
  CALL parallel_global_sum(REALMAXVAL=cfl_out)

  DO i = 1, nwlt
     maxMa = MIN(MAX( SQRT(SUM((myulocal(i,nvel(1):nvel(dim))/myulocal(i,nden))**2))/c(i) , maxMa),1.0_pr)
  END DO
  CALL parallel_global_sum(REALMAXVAL=maxMa)
    IF (par_rank.EQ.0) PRINT *, 'max Ma = ', maxMa

END SUBROUTINE user_cal_cfl_cons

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
    INTEGER :: i
    !DO i=1,Nspec-1
    !   u(:,nspc(i)) = u(:,nspc(i))*u(:,nden)
    !END DO
    !DO i=1,dim
    !   u(:,nvel(i)) = u(:,nvel(i))*u(:,nden)
    !END DO
    IF (domean) u(:,1:nprs) = u(:,1:nprs) + u(:,nmen(1):nmen(nprs)) 
  END SUBROUTINE user_pre_process

  SUBROUTINE  user_post_process
    IMPLICIT NONE
    INTEGER :: i
    IF (domean) u(:,1:nprs) = u(:,1:nprs) - u(:,nmen(1):nmen(nprs))  
    !DO i=1,Nspec-1
    !   u(:,nspc(i)) = u(:,nspc(i))/u(:,nden)
    !END DO
    !DO i=1,dim
    !   u(:,nvel(i)) = u(:,nvel(i))/u(:,nden)
    !END DO
  END SUBROUTINE user_post_process

END MODULE user_case
