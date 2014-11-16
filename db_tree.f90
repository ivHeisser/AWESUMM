!-------------------------------------------------------!
! define whether to use C or Fortran style node pointer !
#ifdef TREE_NODE_POINTER_STYLE_C
#undef TREE_NODE_POINTER_STYLE_C
#endif
#ifdef TREE_NODE_POINTER_STYLE_F
#undef TREE_NODE_POINTER_STYLE_F
#endif
#if ((TREE_VERSION == 0) || (TREE_VERSION == 1))
#define TREE_NODE_POINTER_STYLE_C
#elif ((TREE_VERSION == 2) || (TREE_VERSION == 3))
#define TREE_NODE_POINTER_STYLE_F
#else
#error Please define correct TREE_VERSION
#endif
! define whether to use C or Fortran style node pointer !
!-------------------------------------------------------!
#define DECLARE_NODE_POINTER INTEGER(pointer_pr)


#ifdef TREE_NODE_POINTER_STYLE_C
#define DECLARE_NODE_POINTER INTEGER(pointer_pr)
#elif defined TREE_NODE_POINTER_STYLE_F
#define DECLARE_NODE_POINTER TYPE(node), POINTER
#endif

!#define INTEGER8_DEBUG_AR   

MODULE db_tree
  USE precision
  USE shared_functions

!!$  USE wlt_trns_vars

#if ((TREE_VERSION == 2) || (TREE_VERSION == 3))
    USE tree_database_f      ! use Fortran database instead of C/C++ tree
#endif

  IMPLICIT NONE
  PRIVATE
  REAL(pr), DIMENSION(:), ALLOCATABLE :: fvec
  INTEGER, PUBLIC  :: j_mn_init_DB
  INTEGER, DIMENSION(:), ALLOCATABLE :: mxyz_DB, nxyz_DB, prd_DB
  INTEGER, DIMENSION(:), ALLOCATABLE :: ixyz_DB, ixyz1_DB, ixyz_wlt_DB, ixyz_shift
  INTEGER, DIMENSION(:), ALLOCATABLE :: i_l, i_h  
  INTEGER*8, DIMENSION(:), ALLOCATABLE :: i_p     
  INTEGER, DIMENSION(:), ALLOCATABLE, PUBLIC :: ivec
  INTEGER, DIMENSION(:,:), ALLOCATABLE :: wlt_type_DB
  INTEGER, ALLOCATABLE :: lh_diff(:,:,:,:,:,:), lh_wlt(:,:,:,:,:,:,:)
  REAL (pr), DIMENSION (:,:), ALLOCATABLE, PUBLIC :: xx_DB, h_DB
#ifdef COP_1
  ! COP_1 - compilation optimization parameter 1 - define to call wgh_DB() as a function
  !         and save memory for large J_MX .inp parameters
  PRIVATE :: wgh_DB
  PRIVATE :: wgh_df_DB 
#else
  !         default is undefined and wgh_DB() is an allocatable array
  REAL(pr), ALLOCATABLE :: wgh_DB(:,:,:,:,:,:)
  REAL(pr), ALLOCATABLE :: wgh_df_DB(:,:,:,:,:,:)  
#endif

  INTEGER, DIMENSION(0:14), PUBLIC :: idp
  INTEGER, PARAMETER, PUBLIC ::   pos_sig    = 0,  & !   /* 00 0000 0001 */    1
                                  pos_adj    = 1,  & !   /* 00 0000 0010 */    2
                                  pos_gho    = 2,  & !   /* 00 0000 0100 */    4
                                  pos_old    = 3,  & !   /* 00 0000 1000 */    8
                                  pos_msk    = 4,  & !   /* 00 0001 0000 */   16
                                  pos_amr    = 7,  & !   /* 00 1000 0000 */  128
                                  pos_in     = 8,  & !   /* 01 0000 0000 */  256
                                  pos_in_old = 9     !   /* 10 0000 0000 */  512
  INTEGER, PARAMETER, PUBLIC ::   list_sig = 1,  & !   significant + adjacent points
       list_gho = 2,  & !   ghost points only
       list_all = 3     !   significant + adjacent + ghost  points

  INTEGER, PARAMETER, PUBLIC ::   beg_list = 1, end_list = 0 ! parameters to control whehter point is added to the end or beginning of the list
  INTEGER, PARAMETER :: predict_stage = 0, update_stage = 1, low_limit  = 0, high_limit  = 1
  ! index in integer vector in DB:
  INTEGER, PARAMETER, PUBLIC ::  nvarI_nwlt = 1, & ! inverse maping to 1...nwlt
       nvarI_jD   = 2    ! derivative level
  INTEGER, PARAMETER, PRIVATE :: NvecI_DB   = 2    ! # of integer positions per node in tree-structure
  INTEGER, PRIVATE ::            NvecR_DB          !NvecR_DB - # of real(pr) variables per node in tree-structure

  !????????????????????????????
  INTEGER, DIMENSION (:,:), ALLOCATABLE, PUBLIC:: indx
  !????????????????????????????
!!$  LOGICAL :: first_call_of_sig_adapt ! true for the first significant_DB call from adapt_grid
  LOGICAL :: first_call_of_DBIB = .TRUE.


  !===================================================================!
  !               PUBLIC FUNCTIONS AND SUBROUTINES                    !  
  !===================================================================!

  PUBLIC :: add_ghost_DB,      &
       add_nodes_DB,           &
       adjacent_wlt_DB,        &
       bnd_zone_DB,            &
       clean_DB,               &
       clean_id_DB,            &
       clean_id_by_list,       &
       compare_DB,             &
       count_DB,               &
       count_DB_InternalBoundary, &
       diff_diag_aux_DB,       &
       indices_DB,             &
       init_DB_tree_aux,       & ! set tree and the domain decomposition
       ixyz2j_DB,              &
       read_DB,                &
       reconstr_check_DB,      &
       set_id,                 &
       setup_lh_bounds_DB,     & ! set low/high bounds
       significant_wlt_DB,     &
       test_DB_values,         &
       weights_DB,             &
       wlt_diff_DB,            &
       wlt_trns_DB,            &
       wlt_trns_aux_DB,        &
       write_DB,               &
       zone_wlt_DB,            &
       is_ok,                  & ! tests if node pointer is valid
       make_list_and_request,  & ! make list of the nodes to request from other processors
       request_boundary_nodes, & ! request unknown number of boundary nodes from other processors
       make_list_and_inform,   & ! make list of the nodes and send them to other processors
       make_lists_for_communications, &         ! the first part of make_list_and_request()
       diagnostics_list_id,    & ! used to check IDs on a given list
       add_plane_DB,           & ! adds plane
       add_line_DB,            & ! adds line
       add_point_DB,           & ! adds point
       setup_face_lines          ! setup sizes for working_lines structure
     
#ifdef MULTIPROC
  PUBLIC :: add_ghost_DB_parallel_antea, &
       add_ghost_DB_parallel_postea,     &
       request_known_list,               &     ! and the second part of it
       check_active_nodes_per_tree_DB
#endif

!!!!!!!!!!!!!!!! once interface functions are written, these need to be replaced by interface functions
!!!!!!!!!!!!!!!! also variable declared public need to be set proivite and nouse for them in main program.
  
CONTAINS


#ifdef COP_1
  ! COP_1 - compilation optimization parameter 1 - define to call wgh_DB() as a function
  !         and save memory for large J_MX .inp parameters
  !         default is undefined and wgh_DB() is an allocatable array
  FUNCTION wgh_DB (ipm, i, j, wlt_fmly, trnsf_type, idim)
    USE wlt_trns_util_mod ! wgh
    USE wlt_vars          ! j_mx
    INTEGER, INTENT(IN) :: &
         ipm,              & ! -2*MAX(MAXVAL(n_prdct),MAXVAL(n_updt)) : 2*MAX(MAXVAL(n_prdct),MAXVAL(n_updt))
         i,                & ! 0:MAXVAL(nxyz_DB)
         j,                & ! 2:j_mx
         wlt_fmly,         & ! 0:n_wlt_fmly
         trnsf_type,       & ! 0:n_trnsf_type
         idim                ! 1:dim
    INTEGER :: step, step2, stage
    REAL(pr) :: wgh_DB
    
    step = 2**(j_mx-j)
    step2 = 2*step
#ifdef MULTIPROC
    stage = predict_stage
#else
    stage = ( predict_stage*MOD(i,step2) + update_stage*(step-MOD(i,step2)) )/step
#endif
    wgh_DB = wgh (ipm, i, &
         lh_wlt(low_limit, stage, wlt_fmly, trnsf_type, j, i, idim), &
         lh_wlt(high_limit,stage, wlt_fmly, trnsf_type, j, i, idim), &
         step, prd_DB(idim), nxyz_DB(idim), xx_DB(0:nxyz_DB(idim),idim))

  END FUNCTION wgh_DB
  
  
  
  FUNCTION wgh_df_DB (ipm, i, j, meth, order, idim)
    USE wlt_trns_util_mod ! wgh
    USE wlt_vars          ! j_mx
    INTEGER, INTENT(IN) :: &
         ipm,              & ! -2*n_diff-1 : 2*n_diff+1
         i,                & ! 0:MAXVAL(nxyz_DB)
         j,                & ! j_mx
         meth,             & ! 0:n_df
         order,            & ! 1:2
         idim                ! 1:dim
                             ! wgh_df_DB(-2*n_diff-1:2*n_diff+1,0:MAXVAL(nxyz_DB),j_mx,0:n_df,1:2,1:dim)
    INTEGER :: step
    REAL(pr) :: wgh_df_DB

    step = 2**(j_mx-j)

    wgh_df_DB = diff_wgh (ipm, i, &
                lh_diff(meth, order, low_limit,  j, i, idim), &  
                lh_diff(meth, order, high_limit, j, i, idim), &  
                step, prd_DB(idim), nxyz_DB(idim), xx_DB(0:nxyz_DB(idim),idim), h_DB(j,idim), order)
                
!diff_wgh(ipm, i, i_l(idim), i_h(idim), step, prd_DB(idim), nxyz_DB(idim), xx_DB(0:nxyz_DB(idim),idim), h_DB(j,idim), order)
  END FUNCTION wgh_df_DB
  
#endif


  !===================================================================!
  !               INTERFACE LAYER PUBLIC SUBROUTINES                  !  
  !===================================================================!


  !===================================================================!
  !               PRIVITE DATABASE FUNCTIONS AND SUBROUTINES          !  
  !===================================================================!

  SUBROUTINE init_DB_tree_aux( nvec )
    USE io_3D_vars              ! IC_from_file
    USE wlt_vars                ! j_tree_root
    USE parallel                ! parallel domain decompose()
    USE debug_vars
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nvec
    INTEGER  :: i
    LOGICAL :: domain_change    ! parallel domain decompose() output parameter
    INTEGER :: number_of_trees, IC_number_of_trees, i_pt(0:dim), IC_i_pt(0:dim), t_coord(1:dim), IC_coord(1:dim), IC_i, IC_j_tree_root, ONE(dim), N_tree_split

    NvecR_DB = nvec
    
    ! test if previously allocated - for multiple init_DB calls in post-processing
    IF(.NOT.ALLOCATED(mxyz_DB)) ALLOCATE(mxyz_DB(1:dim))
    IF(.NOT.ALLOCATED(nxyz_DB)) ALLOCATE(nxyz_DB(1:dim))
    IF(.NOT.ALLOCATED(prd_DB))  ALLOCATE(prd_DB(1:dim))
    IF(.NOT.ALLOCATED(ixyz_DB)) ALLOCATE(ixyz_DB(1:dim))
    IF(.NOT.ALLOCATED(ixyz1_DB)) ALLOCATE(ixyz1_DB(1:dim))
    IF(.NOT.ALLOCATED(ixyz_wlt_DB)) ALLOCATE(ixyz_wlt_DB(1:dim))
    IF(.NOT.ALLOCATED(ixyz_shift)) ALLOCATE(ixyz_shift(1:dim))
    IF(.NOT.ALLOCATED(ivec)) ALLOCATE(ivec(1:dim))
    IF(.NOT.ALLOCATED(fvec)) ALLOCATE(fvec(1:NvecR_DB))
    IF(.NOT.ALLOCATED(i_l)) ALLOCATE(i_l(1:dim))
    IF(.NOT.ALLOCATED(i_h)) ALLOCATE(i_h(1:dim))
    IF(.NOT.ALLOCATED(i_p)) ALLOCATE(i_p(0:dim))

    mxyz_DB(1:dim) = mxyz(1:dim)
    prd_DB(1:dim)  = prd(1:dim)
    nxyz_DB = mxyz_DB * 2**(j_mx-1)
    !------------- node id classes -----------------
    DO i = 0,14
       idp(i) = IBSET(0,i)
    END DO
    DO i = 1,dim
       ivec(i) = dim-i+1
    END DO
    i_p(0) = 1
    
    
    
    IF( (IC_restart_mode > 0) .AND. (IC_RES_VERSION .EQ. 5) ) THEN
#ifdef MULTIPROC
!!!!    IF( (IC_restart_mode > 0) .AND. (IC_COMMONFILE) ) THEN

#define init_DB_tree_aux_DEBUG  

       ONE(1:dim) = 1
       number_of_trees = PRODUCT( mxyz(1:dim)*2**(j_tree_root-1) + ONE(1:dim) - prd(1:dim) )

       IF (ALLOCATED(par_proc_tree)) DEALLOCATE(par_proc_tree) ! one rank per one tree number
       IF (ALLOCATED(Nwlt_per_Tree)) DEALLOCATE(Nwlt_per_Tree) ! active wavelets per tree
       ALLOCATE( par_proc_tree(1:number_of_trees) )
       ALLOCATE( Nwlt_per_Tree(1:number_of_trees) )

       IC_number_of_trees = SIZE( IC_par_proc_tree )
       ! find IC_j_tree_root level
       IC_j_tree_root = 1
       DO WHILE (IC_number_of_trees.NE.PRODUCT( IC_mxyz_global(1:dim)*2**(IC_j_tree_root-1) + ONE(1:dim) - IC_prd_global(1:dim) ) )
          IC_j_tree_root = IC_j_tree_root + 1
       END DO
!!$    PRINT *, 'IC_j_tree_root=',IC_j_tree_root
!!$    PRINT *, 'j_tree_root   =',j_tree_root
       ! pass through par_proc_tree(1:number_of_trees);
       ! recompute tree coordinates into IC_number_of_trees(1:IC_number_of_trees);
       ! find out to which processor belongs each tree of the current processor
       i_pt(0) = 1
       IC_i_pt(0) = 1
       DO i=1,dim
          i_pt(i) = i_pt(i-1)*( mxyz(i)*2**(j_tree_root-1) + 1 - prd(i) )
          IC_i_pt(i) = IC_i_pt(i-1)*( IC_mxyz_global(i)*2**(IC_j_tree_root-1) + 1 - IC_prd_global(i) )
       END DO


       !OLEG: 07.14.2011 BEGIN CHANGES for beter load balancing of restart files
       ! Assign par_proc_tree and Nwlt_per_Tree based on IC_par_proc_tree and IC_Nwlt_per_Tree
       ! NOTE: j_tree_root DOES NOT need to be the same
       ! NOTE: for Nwlt_per_Tree the number of processors does not need to be the same, should always work.
       IF (j_tree_root >= IC_j_tree_root) THEN
          N_tree_split = 2**(dim*(j_tree_root-IC_j_tree_root))
#ifdef init_DB_tree_aux_DEBUG  
          IF (par_rank.EQ.0) PRINT *, 'init_DB_tree_aux     OPTION 1'
!!$       IF(N_tree_split <=0) THEN  ! SANITY CHECK
!!$          WRITE(*,'("ERROR: N_tree_split <=0")') 
!!$          STOP
!!$       END IF
!!$       PRINT *, 'init_DB_tree_aux     j_tree_root     =', j_tree_root
!!$       PRINT *, 'init_DB_tree_aux     IC_j_tree_root  =', IC_j_tree_root
!!$       PRINT *, 'init_DB_tree_aux     SIZE(Nwlt_per_Tree)    =', SIZE(Nwlt_per_Tree)
!!$       PRINT *, 'init_DB_tree_aux     SIZE(IC_Nwlt_per_Tree) =', SIZE(IC_Nwlt_per_Tree)
!!$       PRINT *, 'init_DB_tree_aux     N_tree_split =', N_tree_split
!!$       IF (ALLOCATED(IC_Nwlt_per_Tree))      PRINT *, ' IC_Nwlt_per_Tree   allocated '
!!$       IF (.NOT.ALLOCATED(IC_Nwlt_per_Tree)) PRINT *, ' IC_Nwlt_per_Tree   NOT allocated '
#endif
          DO i=1,number_of_trees
!!$          PRINT *, 'tree #',i
             ! current processor's tree coordinates
             t_coord(1:dim) = INT(MOD(i-1,i_pt(1:dim))/i_pt(0:dim-1))
!!$          PRINT *, 't_coord=',t_coord,'-->',t_coord(1:dim)/2**(j_tree_root-IC_j_tree_root)
             ! the correspondent coordinates in .res file tree
             IC_i = 1+SUM( INT(t_coord(1:dim)/2**(j_tree_root-IC_j_tree_root)) *IC_i_pt(0:dim-1) )
!!$          PRINT *, 'par_rank,i,IC_i =', par_rank,i, IC_i
             Nwlt_per_Tree(i) = INT(IC_Nwlt_per_Tree(IC_i)/N_tree_split) !splits tree with equivipartitioned sub-trees
             ! add counter to make sure it is exact
!!$          PRINT *, ' '
          END DO
       ELSE !NOTE that if j_tree_root < IC_j_tree_root, par_proc_tree can not be recalculated, since it could be double valued.
#ifdef init_DB_tree_aux_DEBUG  
          IF (par_rank.EQ.0) PRINT *, 'init_DB_tree_aux     OPTION 2'
#endif
          Nwlt_per_tree(:)=0
          N_tree_split = 2**(IC_j_tree_root-j_tree_root)
          DO IC_i=1,IC_number_of_trees
             ! coordinates in .res file tree
             t_coord(1:dim) = INT(MOD(IC_i-1,IC_i_pt(1:dim))/IC_i_pt(0:dim-1))
             ! the correspondent current processor's tree coordinates
             i = 1+SUM( t_coord(1:dim)/N_tree_split *i_pt(0:dim-1) )
             Nwlt_per_Tree(i) = Nwlt_per_Tree(i) + IC_Nwlt_per_Tree(IC_i) !Adds multiple trees to one
          END DO
       END IF
    
    
       IF(j_tree_root <= IC_j_tree_root .AND. SUM(Nwlt_per_Tree) /= SUM(IC_Nwlt_per_Tree)) THEN
          WRITE(*,'("ERROR: SUM(Nwlt_per_Tree) /= SUM(IC_Nwlt_per_Tree)")')
          CALl parallel_finalize; STOP
       END IF
    
    
       ! NOTE: if the number of the processors is the same and j_tree_root >= IC_j_tree_root, par_proc_tree can be recalculated from IC_par_proc_tree
       ! NOTE: this should work regardles of the domain_meth, NEED TO BE VERIFIED!!!!!!
       IF (j_tree_root.EQ.IC_j_tree_root .AND. par_size.EQ.IC_par_size .AND. IC_restart_mode.GT.0 ) THEN 
#ifdef init_DB_tree_aux_DEBUG  
          IF (par_rank.EQ.0) PRINT *, 'init_DB_tree_aux     OPTION 3'
#endif
          par_proc_tree(:) = IC_par_proc_tree(:)
       ELSE IF (par_size.EQ.IC_par_size .AND. IC_restart_mode > 0 .AND. j_tree_root > IC_j_tree_root)  THEN 
#ifdef init_DB_tree_aux_DEBUG  
          IF (par_rank.EQ.0) PRINT *, 'init_DB_tree_aux     OPTION 4'
#endif
          N_tree_split = 2**(j_tree_root-IC_j_tree_root)
          DO i=1,number_of_trees
!!$          PRINT *, 'tree #',i
             ! current processor's tree coordinates
             t_coord(1:dim) = INT(MOD(i-1,i_pt(1:dim))/i_pt(0:dim-1))
!!$          PRINT *, 't_coord=',t_coord,'-->',t_coord(1:dim)/2**(j_tree_root-IC_j_tree_root)
             ! the correspondent coordinates in .res file tree
             IC_i = 1+SUM( t_coord(1:dim)/N_tree_split *IC_i_pt(0:dim-1) )
!!$          PRINT *, 'IC_tree #',IC_i
             par_proc_tree(i) = IC_par_proc_tree(IC_i)
!!$          PRINT *, ' IC_par_proc_tree(IC_i)+1 =', IC_par_proc_tree(IC_i)+1
          END DO
       ELSE IF(IC_restart_mode > 0 .AND. domain_meth > 0 .AND. MAXVAL(Nwlt_per_Tree) > 1 ) THEN ! repartition domain with correct load balancing
#ifdef init_DB_tree_aux_DEBUG  
          IF (par_rank.EQ.0) PRINT *, 'init_DB_tree_aux     OPTION 5'
#endif
          !--------------- setup tree structure -----------------------------------------
          ! distribute domains among processors
          ! (j_tree_root will be used in domain decomposition to find the number of trees,
          !   optional integer argument meth - method of decomposition,
          !   par_size, par_rank - set in parallel_init(), par_proc_tree - in domain decomposition)
       
          !   This is the first call of domain partitioning,
          !   the second one is in adapt_grid after synchronizing all the adjacent.
          i = 0
          IF (par_rank.EQ.0) i = verb_level
          CALL parallel_domain_decompose ( &
               domain_change,              &
               VERBLEVEL=i,                &
               METH=domain_meth,           &
               FIRSTCALL=.TRUE.,           &
               USESAVEDPARTITIONING=.TRUE. )
       END IF
       ! The above loop replaces this line.
       !!$    IF (j_tree_root.EQ.IC_j_tree_root .AND. par_size.EQ.IC_par_size .AND. IC_restart_mode.GT.0 .AND. domain_meth.EQ.3) par_proc_tree(:) = IC_par_proc_tree(:)
       !OLEG: 07.14.2011 END CHANGES for beter load balancing of restart files
#endif
    ELSE
       !--------------- setup tree structure -----------------------------------------
       ! distribute domains among processors
       ! (j_tree_root will be used in domain decomposition to find the number of trees,
       !   optional integer argument meth - method of decomposition,
       !   par_size, par_rank - set in parallel_init(), par_proc_tree - in domain decomposition)
 
       !   This is the first call of domain partitioning,
       !   the second one is in adapt_grid after synchronizing all the adjacent.
       i = 0
       IF (par_rank.EQ.0) i = verb_level
       CALL parallel_domain_decompose ( &
            domain_change,              &
            VERBLEVEL=i,                &
            METH=domain_meth,           &
            FIRSTCALL=.TRUE.          )
    
    
    END IF
    


    
    ! initialize the database, inform it about the decomposition
    CALL DB_declare_globals ( mxyz_DB, prd_DB, j_tree_root, j_mx, dim, NvecR_DB, NvecI_DB, &
         par_size, par_rank, par_proc_tree )
    !CALL parallel_finalize; STOP 'in init_DB_tree_aux: 175'

    IF (par_rank.EQ.0.AND. BTEST(debug_level,1) ) THEN
       WRITE(*,'("database is initialized: j_mn =",I3," j_mx =",I3," dim =",I2," NvecR =",I2," NvecI =",I2)') &
            j_mn,j_mx,dim,NvecR_DB,NvecI_DB
       WRITE(*,'("mxyz =(",10(I4,$))') mxyz_DB ; WRITE(*,'(" )")')
       WRITE(*,'("Nxyz =(",10(I8,$))') nxyz_DB ; WRITE(*,'(" )")')
       WRITE(*,'("prd =(",10(I2,$))') prd_DB ; WRITE(*,'(" )")')
    END IF
    
  END SUBROUTINE init_DB_tree_aux

  SUBROUTINE setup_lh_bounds_DB( RESET )
    USE precision
    USE wlt_vars
    USE share_consts
    USE wlt_trns_util_mod
    USE debug_vars
    USE parallel                                         ! Only needed for  PRINT  statements
    IMPLICIT NONE
    INTEGER, INTENT(IN), OPTIONAL :: RESET               ! n_updt/n_prdct has been changed
    INTEGER  :: i, i1, j, jj, ipm 
    INTEGER  :: meth, order
    INTEGER :: idim, wlt_fmly, trnsf_type, step, step2, step_j, step_jj
    INTEGER, DIMENSION(2*dim)::  ibch
    INTEGER, DIMENSION(0:n_df) :: nDD ,ii_l, ii_h, ZERO, ONE
    REAL (pr) :: dxyz(1:dim)
    INTEGER:: do_reset
    INTEGER, PARAMETER :: INI = 15

    INTEGER*8 :: print_number 
    
    ! 1111   - 15 - initial call
    ! 0001   -  1 - reset lh_wlt
    ! 0010   -  2 - lh_diff
    ! 0100   -  4 - wgh_DB
    ! 1000   -  8 - wgh_df_DB
    do_reset = INI
    IF (PRESENT(RESET)) do_reset = RESET
    IF( BTEST(debug_level,4) ) PRINT *, 'setup_lh_bounds_DB: n_prdct, n_updt=', n_prdct, n_updt
    
    
    !----------------- setup grid --------------------
    IF (do_reset.EQ.INI) THEN
       !  lh_wlt(low/high,predict/update,wlt_type(internal/external),j,i,idim)
       IF(.NOT.ALLOCATED(xx_DB)) ALLOCATE(xx_DB(0:MAXVAL(nxyz_DB(1:dim)),1:dim)); xx_DB = 0.0_pr
       IF(.NOT.ALLOCATED(h_DB))  ALLOCATE(h_DB(1:j_mx,dim)); h_DB = 0.0_pr
       
       CALL set_xx (xx_DB,h_DB,nxyz_DB,MAXVAL(nxyz_DB),j_mx)
    END IF
    
    !----------------- setup left and right limits for update and predict stage
    IF (.NOT.ALLOCATED(lh_wlt)) &
         ALLOCATE(lh_wlt(0:1,0:1,0:n_wlt_fmly,0:n_trnsf_type,1:j_mx,0:MAXVAL(nxyz_DB(1:dim)-prd_DB(1:dim)),1:dim))

!PRINT *, '  #INT variables in (lh_wlt) :: ', 2 * 2 * (n_wlt_fmly+1) * (n_trnsf_type+1) * j_mx * ( MAXVAL(nxyz_DB(1:dim)-prd_DB(1:dim)) + 1) * dim
!#ifdef INTEGER8_DEBUG_AR
         IF (par_rank.EQ.0) THEN
            print_number = 2 * 2 * (n_wlt_fmly+1) * (n_trnsf_type+1) * j_mx 
            print_number = print_number * ( MAXVAL(nxyz_DB(1:dim)-prd_DB(1:dim)) + 1) * dim
            PRINT *, '  #INT variables in (lh_wlt) ::  ', print_number
         ENDIF
!#endif


    IF( BTEST(do_reset,0) ) THEN
       IF( BTEST(debug_level,4) ) PRINT *, 'reset lh_wlt'
       lh_wlt = 0
       
       DO wlt_fmly = 0, n_wlt_fmly
          DO trnsf_type = 0,n_trnsf_type 
             ibch(1:2*dim) = 0
             IF(trnsf_type == 1) ibch(1:2*dim) = ibc(1:2*dim)
             DO idim = 1,dim ! transform along idim direction
                DO j=1,j_mx
                   step = 2**(j_mx-j)
                   step2 = 2*step
                   ! PREDICT STAGE
                   DO i = step,nxyz_DB(idim)-prd_DB(idim),step2
                      i_l(idim) = MAX(i-(2*n_prdct(wlt_fmly)-1)*step,ibch(2*idim-1)*step2)
                      i_h(idim) = MIN(i_l(idim)+(2*n_prdct(wlt_fmly)-1)*step2,nxyz_DB(idim)-ibch(2*idim)*step2) 
                      i_l(idim) = MAX(i_h(idim)-(2*n_prdct(wlt_fmly)-1)*step2,ibch(2*idim-1)*step2)
                      i_l(idim) = (1-prd_DB(idim))*i_l(idim) + prd_DB(idim)*( i - (2*n_prdct(wlt_fmly) - 1)*step )
                      i_h(idim) = (1-prd_DB(idim))*i_h(idim) + prd_DB(idim)*( i + (2*n_prdct(wlt_fmly) - 1)*step )
                      i_l(idim) = (i_l(idim) - i - step)/step2
                      i_h(idim) = (i_h(idim) - i - step)/step2
                      IF  (i_l(idim)+i_h(idim)+1 < 0 .AND. i_h(idim) >= 0 .AND. prd(idim) ==0 ) THEN  ! the right boundary
                         i_l(idim) = MAX(i_l(idim),-(i_h(idim)+1)-n_assym_prdct(wlt_fmly,trnsf_type),-(i+step)/step2+ibch(2*idim-1))
                      ELSE IF  (i_l(idim)+i_h(idim)+1 < 0 .AND. i_h(idim) == -1 .AND. prd(idim) ==0 ) THEN  ! right on the right internal transform boundary
                         i_l(idim) = MAX(i_l(idim),-1-n_assym_prdct_bnd(wlt_fmly,trnsf_type),-(i+step)/step2+ibch(2*idim-1) )
                      ELSE IF  (i_l(idim)+i_h(idim)+1 > 0 .AND. i_l(idim) < 0 .AND. prd(idim) ==0 ) THEN    !  the left boundary
                         i_h(idim) = MIN(i_h(idim),-i_l(idim)-1+n_assym_prdct(wlt_fmly,trnsf_type),(nxyz_DB(idim)-i-step)/step2-ibch(2*idim) )
                      ELSE IF  (i_l(idim)+i_h(idim)+1 > 0 .AND. i_l(idim) == 0 .AND. prd(idim) ==0 ) THEN   ! right on the left internal transform boundary
                         i_h(idim) = MIN(i_h(idim),n_assym_prdct_bnd(wlt_fmly,trnsf_type),(nxyz_DB(idim)-i-step)/step2-ibch(2*idim))   
                      END IF
                      lh_wlt(low_limit, predict_stage,wlt_fmly,trnsf_type,j,i,idim) = i_l(idim)
                      lh_wlt(high_limit,predict_stage,wlt_fmly,trnsf_type,j,i,idim) = i_h(idim)
!!$                      IF (par_rank.EQ.0) PRINT *, 'lh_wlt prd',&
!!$                           low_limit, high_limit, predict_stage,wlt_fmly,trnsf_type,j,i,idim, i_l(idim),i_h(idim)
                      
                   END DO
                   ! UPDATE STAGE
                   DO i = 0,nxyz_DB(idim)-prd_DB(idim),step2
                      i_l(idim) = MAX(i-(2*n_updt(wlt_fmly)-1)*step,step)
                      i_h(idim) = MIN(i_l(idim)+(2*n_updt(wlt_fmly)-1)*step2,nxyz_DB(idim)-step) 
                      i_l(idim) = MAX(i_h(idim)-(2*n_updt(wlt_fmly)-1)*step2,step)
                      i_l(idim) = (1-prd_DB(idim))*i_l(idim) + prd_DB(idim)*( i - (2*n_updt(wlt_fmly) - 1)*step )
                      i_h(idim) = (1-prd_DB(idim))*i_h(idim) + prd_DB(idim)*( i + (2*n_updt(wlt_fmly) - 1)*step )
                      i_l(idim) = (i_l(idim) - i - step)/step2
                      i_h(idim) = (i_h(idim) - i - step)/step2
                      IF  (i_l(idim)+i_h(idim)+1 < 0 .AND. i_h(idim) >= 0 .AND. prd(idim) == 0) THEN                              ! the right boundary
                         i_l(idim) = MAX(i_l(idim),-(i_h(idim)+1)-n_assym_updt(wlt_fmly,trnsf_type),-i/step2)
                      ELSE IF  (i_l(idim)+i_h(idim)+1 < 0 .AND. i_h(idim) == -1 .AND. prd(idim) == 0) THEN                        ! right on the right boundary
                         i_l(idim) = MAX(i_l(idim),-1-n_assym_updt_bnd(wlt_fmly,trnsf_type),-i/step2)
                      ELSE IF  (i_l(idim)+i_h(idim)+1 > 0 .AND. i_l(idim) < 0 .AND. prd(idim) == 0) THEN                          !  the left boundary
                         i_h(idim) = MIN(i_h(idim),-i_l(idim)-1+n_assym_updt(wlt_fmly,trnsf_type),(nxyz_DB(idim)-i)/step2-1)
                      ELSE IF  (i_l(idim)+i_h(idim)+1 > 0 .AND. i_l(idim) == 0 .AND. prd(idim) == 0) THEN                         ! right on the left boundary
                         i_h(idim) = MIN(i_h(idim),n_assym_updt_bnd(wlt_fmly,trnsf_type),(nxyz_DB(idim)-i)/step2-1)   
                      END IF
                      lh_wlt(low_limit, update_stage,wlt_fmly,trnsf_type,j,i,idim) = i_l(idim)
                      lh_wlt(high_limit,update_stage,wlt_fmly,trnsf_type,j,i,idim) = i_h(idim)
!!$                      IF (par_rank.EQ.0) PRINT *, 'lh_wlt upd',&
!!$                           low_limit, high_limit, update_stage,wlt_fmly,trnsf_type,j,i,idim, i_l(idim), i_h(idim)
                   END DO
                END DO
             END DO
          END DO
       END DO
    END IF


    !----------------- setup left and right limits for derivative stencils
    !    lh_diff(meth,diff(1/2),low_limit/high_limit(0/1),j,ix_idim,idim)
    IF (.NOT.ALLOCATED(lh_diff) ) &
         ALLOCATE(lh_diff(0:n_df,1:2,0:1,1:j_mx,0:MAXVAL(nxyz_DB(1:dim)-prd_DB(1:dim)),1:dim))
 
         
!PRINT *, '  #INT variables in (lh_diff) :: ', (n_df+1) * 2 * 2 * j_mx * ( MAXVAL(nxyz_DB(1:dim)-prd_DB(1:dim)) + 1) * dim  !AR 2/10/2011!
!#ifdef INTEGER8_DEBUG_AR
         IF (par_rank.EQ.0) THEN
            print_number = (n_df+1) * 2 * 2 * j_mx 
            print_number = print_number * ( MAXVAL(nxyz_DB(1:dim)-prd_DB(1:dim)) + 1) * dim
            PRINT *, '  #INT variables in (lh_diff) :: ', print_number
         ENDIF
!#endif
         
         
    IF ( BTEST(do_reset,1) ) THEN
       IF( BTEST(debug_level,4) ) PRINT *, 'reset lh_diff'
       lh_diff = 0
       ZERO = 0; ONE = 1
       DO meth = 0, n_df
          IF(meth == 0) THEN 
             nDD(meth)=1
          ELSE IF(meth == 1) THEN 
             nDD(meth)=n_diff
          ELSE IF(meth == 2) THEN 
             nDD(meth)=1
          ELSE IF(meth == 3) THEN 
             nDD(meth)=n_diff
          ELSE IF(meth == 4) THEN 
             nDD(meth)=1
          ELSE IF(meth == 5) THEN 
             nDD(meth)=n_diff
          END IF
       END DO
       DO idim = 1,dim
          DO j=1,j_mx
             step_j = 2**(j_mx-j)
             DO i = 0,nxyz_DB(idim)-prd_DB(idim),step_j
                DO jj = j,j_mx
                   step_jj = 2**(j_mx-jj)
                   !---------------------- 1-st derivative in idim-direction ---------------
                   ii_l =-MIN(ONE*i/step_jj,nDD)
                   ii_h = ii_l+2*nDD
                   ii_h = MIN(ii_h, ONE*(nxyz_DB(idim)-i)/step_jj)
                   ii_l = ii_h-2*nDD
                   ii_l = (1-prd_DB(idim))*MAX(MIN(ii_l,ZERO),-ONE*i/step_jj) + prd_DB(idim)*(-nDD)
                   ii_h = (1-prd_DB(idim))*MIN(MAX(ii_h,ZERO),ONE*(nxyz_DB(idim)-i)/step_jj) + prd_DB(idim)*(nDD)
                   WHERE ( ii_l+ii_h == 0)                                           ! the middle of the domain
                      ii_l = ii_l+forward_bias
                      ii_h = ii_h-backward_bias
                   ELSEWHERE (ii_l+ii_h < 0 .AND. ii_h > 0)        ! the right boundary
                      !swapping the backward_bias <-> forward_bias 
                      ii_l = MIN(MAX(ii_l,-ii_h-nd_assym,-ONE*i/step_jj),ii_h-ONE)           
!OLD                      ii_l = ii_l+backward_bias !swapping the rigth boundary only
!OLD                      ii_h = ii_h-forward_bias
!!$                      ii_l = ii_l+forward_bias !swapping the rigth boundary only
!!$                      ii_h = ii_h-backward_bias
                   ELSEWHERE (ii_l+ii_h < 0 .AND. ii_h == 0)                         ! right on the right boundary
                      ii_l = MIN(MAX(ii_l,-nd_assym_bnd,-ONE*i/step_jj),ii_h-ONE)
                   ELSEWHERE (ii_l+ii_h > 0 .AND. ii_l < 0 )       !  the left boundary
                      ii_h = MAX(MIN(ii_h,-ii_l+nd_assym,ONE*(nxyz_DB(idim)-i)/step_jj),ii_l+ONE)
!!$                      ii_l = ii_l+forward_bias
!!$                      ii_h = ii_h-backward_bias
                   ELSEWHERE (ii_l+ii_h > 0 .AND. ii_l == 0 )                        ! right on the left boundary
                      ii_h = MAX(MIN(ii_h,nd_assym_bnd,ONE*(nxyz_DB(idim)-i)/step_jj),ii_l+ONE)    !comment if do not want reduce the order of derivative 
                   END WHERE
                   IF(ANY(ii_l >= ii_h)) THEN
                      PRINT *, 'ii_l >= ii_h'
                   END IF
                   WHERE ( ii_l >= ii_h )  ! recover unbiased case 
                      ii_l = ii_l-forward_bias
                      ii_h = ii_h+backward_bias
                   END WHERE
                   
                   lh_diff(0:n_df,1,low_limit ,jj,i,idim) = ii_l(0:n_df)
                   lh_diff(0:n_df,1,high_limit,jj,i,idim) = ii_h(0:n_df)
                   !---------------------- 2-nd derivative in x-direction ---------------
                   ii_l =-MIN(ONE*i/step_jj,nDD)
                   ii_h = ii_l+2*nDD
                   ii_h = MIN(ii_h, ONE*(nxyz_DB(idim)-i)/step_jj)
                   ii_l = ii_h-2*nDD
                   WHERE( ii_l > -nDD ) ii_h = ii_h+ONE
                   WHERE( ii_h < nDD ) ii_l = ii_l-ONE
                   ii_l = (1-prd_DB(idim))*MAX(ii_l,-ONE*i/step_jj) + prd_DB(idim)*(-nDD)
                   ii_h = (1-prd_DB(idim))*MIN(ii_h,ONE*(nxyz_DB(idim)-i)/step_jj) + prd_DB(idim)*(nDD)
                   WHERE(ii_l+ii_h<0) &
                        ii_l = MIN(MAX(ii_l,-ii_h-nd2_assym),ii_h-2*ONE)
                   WHERE(ii_l+ii_h>0) &
                        ii_h = MAX(MIN(ii_h,-ii_l+nd2_assym),ii_l+2*ONE)
                   WHERE(ii_l+ii_h < 0 .AND. ii_h == 0 ) &
                        ii_l = MIN(MAX(ii_l,-nd2_assym_bnd,-ONE*i/step_jj),ii_h-2*ONE)
                   WHERE(ii_l+ii_h > 0 .AND. ii_l == 0 ) &
                        ii_h = MAX(MIN(ii_h,nd2_assym_bnd,ONE*(nxyz_DB(idim)-i)/step_jj),ii_l+2*ONE)
                   lh_diff(:,2,low_limit ,jj,i,idim) = ii_l
                   lh_diff(:,2,high_limit,jj,i,idim) = ii_h
                END DO
             END DO
          END DO
       END DO
    END IF
    
    IF ( BTEST(debug_level,4) ) &
         PRINT *,'finish setting lh_bounds'
    

  
    !PRINT *, 'UUUUUUUUUUUUUUUUUUUUUUUUUUu', j_lev
    !----------------- setup weights for wavelet transform
    !    lh_diff(meth,diff(1/2),low_limit/high_limit(0/1),j,ix_idim,idim)

    
    IF ( BTEST(do_reset,2) ) THEN

!#ifdef INTEGER8_DEBUG_AR
       IF (par_rank.EQ.0) THEN
         !PRINT *, '  #REAL variables saved (wgh_DB) :: ', (2*MAX(MAXVAL(n_prdct),MAXVAL(n_updt))+2*MAX(MAXVAL(n_prdct),MAXVAL(n_updt))+1) * (MAXVAL(nxyz_DB)+1) * (j_mx-1) * (wlt_fmly+1) * (n_trnsf_type+1) * dim  !AR 2/8/2011!
          print_number = (2*MAX(MAXVAL(n_prdct),MAXVAL(n_updt))+2*MAX(MAXVAL(n_prdct),MAXVAL(n_updt))+1) * (MAXVAL(nxyz_DB)+1)
          print_number = print_number * (j_mx-1) * (wlt_fmly+1) * (n_trnsf_type+1) * dim
#ifdef COP_1
          PRINT *, '  #REAL variables saved (wgh_DB)    :: ', print_number
#else
          PRINT *, '  #REAL variables in (wgh_DB)    :: ', print_number
#endif
       ENDIF
!#endif


#ifdef COP_1
  ! COP_1 - compilation optimization parameter 1 - define to call wgh_DB() as a function
  !         and save memory for large J_MX .inp parameters
  !         default is undefined and wgh_DB() is an allocatable array
#else
       IF (ALLOCATED(wgh_DB)) DEALLOCATE( wgh_DB )
       ALLOCATE( wgh_DB(-2*MAX(MAXVAL(n_prdct),MAXVAL(n_updt)) : 2*MAX(MAXVAL(n_prdct),MAXVAL(n_updt)), &
            0:MAXVAL(nxyz_DB), 2:j_mx, 0:wlt_fmly, 0:n_trnsf_type, 1:dim)) 
       
       IF( BTEST(debug_level,4) ) PRINT *, 'reset wgh_DB'
       !no WT on level 1, internal/normal transform
       !PRINT *, -2*MAX(MAXVAL(n_prdct),MAXVAL(n_updt)), &
       !	MAXVAL(nxyz_DB),j_mx, wlt_fmly, n_trnsf_type, dim
!!$       PRINT *, nxyz_DB, prd_DB, low_limit, high_limit, predict_stage,wlt_fmly,trnsf_type
       DO trnsf_type = 0,n_trnsf_type
          DO wlt_fmly = 0,n_wlt_fmly
             DO idim = 1,dim ! transform along idim direction
                DO j = 2,j_mx
                   step = 2**(j_mx-j)
                   step2 = 2*step
                   !****** PREDICT STAGE ****** 
                   DO i = step,nxyz_DB(idim)-prd_DB(idim),step2
                      i_l(idim) = lh_wlt(low_limit, predict_stage,wlt_fmly,trnsf_type,j,i,idim)
                      i_h(idim) = lh_wlt(high_limit,predict_stage,wlt_fmly,trnsf_type,j,i,idim)
                      !PRINT *, i_l(idim),i_h(idim)
                      !IF ( j <= 2 ) &
                           !PRINT *, '@', trnsf_type, wlt_fmly, idim, i, i_l(idim), i_h(idim), &
                           !wgh_DB(i_l(idim):i_h(idim),i,j,wlt_fmly,trnsf_type,idim)
                      DO ipm = i_l(idim),i_h(idim)
                         !PRINT *, ipm, i, j, wlt_fmly,trnsf_type,idim

                         wgh_DB(ipm,i,j,wlt_fmly,trnsf_type,idim) =  &
                              wgh (ipm, i, i_l(idim), i_h(idim), step, prd_DB(idim), nxyz_DB(idim), xx_DB(0:nxyz_DB(idim),idim))
                         !@@@@
                      END DO
                   END DO
                   !****** UPDATE STAGE ****** 
                   DO i = 0,nxyz_DB(idim)-prd_DB(idim),step2
                      i_l(idim) = lh_wlt(low_limit, update_stage,wlt_fmly,trnsf_type,j,i,idim)
                      i_h(idim) = lh_wlt(high_limit,update_stage,wlt_fmly,trnsf_type,j,i,idim)
                      DO ipm = i_l(idim),i_h(idim)
                         wgh_DB(ipm,i,j,wlt_fmly,trnsf_type,idim) =  &
                              wgh (ipm, i, i_l(idim), i_h(idim), step, prd_DB(idim), nxyz_DB(idim), xx_DB(0:nxyz_DB(idim),idim))
                      END DO
                   END DO
                END DO
             END DO
          END DO
       END DO
#endif
    END IF
    
    
    !----------------- setup weights for derivatives
    !    lh_diff(meth,diff(1/2),low_limit/high_limit(0/1),j,ix_idim,idim)
    
    IF ( BTEST(do_reset,3) ) THEN

!#ifdef INTEGER8_DEBUG_AR
       IF (par_rank.EQ.0) THEN
          print_number = (2*n_diff+1+2*n_diff+2) * (MAXVAL(nxyz_DB)+1)
          print_number = print_number * j_mx * (n_df+1) * 2 * dim
#ifdef COP_1
          PRINT *, '  #REAL variables saved (wgh_df_DB) :: ', print_number
#else
          PRINT *, '  #REAL variables in (wgh_df_DB) :: ', print_number
#endif
       ENDIF
!#endif


#ifdef COP_1
  ! This   #ifdef   is added by AR on 2/8/2011
  !
  ! COP_1 - compilation optimization parameter 1 - define to call wgh_df_DB() as a function
  !         and save memory for large J_MX .inp parameters
  !         default is undefined and wgh_df_DB() is an allocatable array
#else
       IF (ALLOCATED(wgh_df_DB)) DEALLOCATE( wgh_df_DB )
       ALLOCATE(wgh_df_DB(-2*n_diff-1:2*n_diff+1,0:MAXVAL(nxyz_DB),j_mx,0:n_df,1:2,1:dim))
       IF( BTEST(debug_level,4) ) PRINT *, 'reset wgh_df_DB'
       DO order = 1,2
          DO meth = 0, n_df
             DO j = 1, j_mx
                step = 2**(j_mx-j)
                DO idim = 1,dim
                   DO i = 0,nxyz_DB(idim)-prd_DB(idim),step
                      i_l(idim)  = lh_diff(meth, order, low_limit,  j, i, idim)
                      i_h(idim)  = lh_diff(meth, order, high_limit, j, i, idim)
                      !PRINT *, meth, order, high_limit, j, i, idim
                      !PRINT *, i_l(idim),i_h(idim)

                      DO ipm = i_l(idim),i_h(idim)
                         i1 = (1-prd_DB(idim))*(i+ipm*step) &
                              + prd_DB(idim)*MOD(i+ipm*step+9*nxyz_DB(idim),nxyz_DB(idim))
                         wgh_df_DB(ipm,i,j,meth,order,idim) = &
                              diff_wgh(ipm, i, i_l(idim), i_h(idim), step, prd_DB(idim), nxyz_DB(idim), xx_DB(0:nxyz_DB(idim),idim), h_DB(j,idim), order)

                      END DO
                   END DO
                END DO
             END DO
          END DO
       END DO
#endif           
    END IF

  END SUBROUTINE setup_lh_bounds_DB

!!$  SUBROUTINE initialize_indices_DB(FreshStart)
!!$    USE wlt_vars
!!$    IMPLICIT NONE
!!$    LOGICAL, INTENT(IN) :: FreshStart
!!$    INTEGER :: i, step
!!$
!!$    IF ( .NOT. FreshStart ) THEN !Restart version
!!$       !------------- add here later ------------------
!!$       PRINT *, 'THIS OPTIONS NEEDS TO BE ADDED'
!!$       STOP
!!$    ELSE  !first initialization call
!!$       j_lev = MIN(j_mn_init_DB,j_mx)
!!$       step = 2**(j_mx - j_lev)
!!$       i_p(1:dim) = INT((nxyz_DB(:)-prd_DB(:))/step) + 1
!!$       DO i =1, dim
!!$          i_p(i) = i_p(i-1)*i_p(i)
!!$       END DO
!!$       DO i = 1,i_p(dim)
!!$          ixyz_DB = INT(MOD(i-1,i_p(1:dim))/i_p(0:dim-1))*step
!!$          CALL set_id(ixyz_DB,j_mx,pos_sig,beg_list)
!!$       END DO
!!$    END IF
!!$
!!$  END SUBROUTINE initialize_indices_DB

  SUBROUTINE indices_DB (proc_l, proc_h)
    USE sizes
    USE wlt_vars
    USE wlt_trns_vars       ! indx_DB
    USE parallel            ! par_size
    IMPLICIT NONE
    INTEGER, INTENT(IN), OPTIONAL :: proc_l, proc_h   ! for processors [proc_l, proc_h]
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER  :: i, j, j_df, j_lv, proc
    INTEGER, DIMENSION(dim) :: wlt, face
    INTEGER, DIMENSION(0:dim) :: i_p_face, i_p_wlt
    INTEGER :: step_DB, wlt_type, face_type, ibndr, ishift, ii
    INTEGER :: iaux(nvarI_nwlt:nvarI_jD), proc_l_, proc_h_
    INTEGER, DIMENSION(dim) :: ixyz


#ifdef INTEGER8_DEBUG_AR
                      WRITE (*,'(A, I2, A, 2I)')    'indices_DB par_rank=', par_rank, ' nvarI_nwlt,nvarI_jD ', nvarI_nwlt, nvarI_jD
#endif

    
    proc_l_ = 0
    proc_h_ = par_size-1
    IF (PRESENT(proc_l)) proc_l_ = proc_l
    IF (PRESENT(proc_h)) proc_h_ = proc_h
    

    ! creatig forward and backward mapping, in future has to go thrhough wavelt families and levels to create DB own indx.
    step_DB = 2**(j_mx-j_lev)
    i_p(0) = 1
    i_p_face(0) = 1
    i_p_wlt(0) = 1
    DO i=1,dim
       i_p_face(i) = i_p_face(i-1)*3
       i_p_wlt(i) = i_p_wlt(i-1)*2
!!$       i_p(i) = i_p(i-1)*(1+nxyz_DB(i))
       i_p(i) = i_p(i-1)*(1+nxyz(i))
    END DO

    !
    !================== Set up list of pointes based on wlt_type, face_type, j, j_diff, 
    !                   where j_diff is the level at which derivative is taken
    !
    !
    !initializing
    !
    IF(.NOT.ALLOCATED(indx_DB)) THEN
       ALLOCATE(indx_DB(1:j_mx,0:2**dim-1,0:3**dim-1,1:j_mx))
       DO j = 1, j_mx
          DO wlt_type = MIN(j-1,1),2**dim - 1
             DO face_type = 0, 3**dim - 1
                DO j_df = 1, j_mx
                   NULLIFY (indx_DB(j_df,wlt_type,face_type,j)%p)
                   indx_DB(j_df,wlt_type,face_type,j)%real_length = 0
                END DO
             END DO
          END DO
       END DO
    END IF
    indx_DB(:,:,:,:)%length = 0
    indx_DB(:,:,:,:)%shift = 1
    !
    ! setting up the indx_DB list
    !
    DO proc = proc_l_, proc_h_
       DO j = 1, j_lev
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_jD, nvarI_jD, j_df )
                      indx_DB(j_df,wlt_type,face_type,j)%length = indx_DB(j_df,wlt_type,face_type,j)%length + 1
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      j_df = c_pointer%ival(nvarI_jD)
                      indx_DB(j_df,wlt_type,face_type,j)%length = indx_DB(j_df,wlt_type,face_type,j)%length + 1
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO
    ! allocating arrays
    DO j = 1, j_lev
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             DO j_df = 1, j_lev
                IF( indx_DB(j_df,wlt_type,face_type,j)%length  /= indx_DB(j_df,wlt_type,face_type,j)%real_length ) THEN
                   ! eventually make smarter allocation algorithm, so 
                   ! if the size is bigger, increasie it by 25% and if smaller than 50% decrease by 25%
                   ! or something like this 
                   IF (indx_DB(j_df,wlt_type,face_type,j)%real_length > 0) THEN
                      DEALLOCATE(indx_DB(j_df,wlt_type,face_type,j)%p)
                      indx_DB(j_df,wlt_type,face_type,j)%real_length = 0
                   END IF
                   IF (indx_DB(j_df,wlt_type,face_type,j)%length  > 0) THEN
                      ALLOCATE(indx_DB(j_df,wlt_type,face_type,j)%p(1:indx_DB(j_df,wlt_type,face_type,j)%length))
                      indx_DB(j_df,wlt_type,face_type,j)%real_length = indx_DB(j_df,wlt_type,face_type,j)%length
                   END IF
                END IF
             END DO
          END DO
       END DO
    END DO

    !--------------- assigning indx_DB
    indx_DB(:,:,:,:)%length = 0
    DO proc = proc_l_, proc_h_
       DO j = 1, j_mx
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_jD, iaux(nvarI_nwlt:nvarI_jD) )
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                      ixyz = ixyz_DB/2**(j_mx-j_lev)
                      j_df = iaux(nvarI_jD)
                      indx_DB(j_df,wlt_type,face_type,j)%length = indx_DB(j_df,wlt_type,face_type,j)%length + 1
                      indx_DB(j_df,wlt_type,face_type,j)%p(indx_DB(j_df,wlt_type,face_type,j)%length)%nptr = c_pointer
                      indx_DB(j_df,wlt_type,face_type,j)%p(indx_DB(j_df,wlt_type,face_type,j)%length)%i = iaux(nvarI_nwlt)
                      indx_DB(j_df,wlt_type,face_type,j)%p(indx_DB(j_df,wlt_type,face_type,j)%length)%ixyz = &
                           1+SUM(ixyz(1:dim)*i_p(0:dim-1)) ! index on j_lev level

#ifdef INTEGER8_DEBUG_AR
!                      IF ( (1+SUM(ixyz(1:dim)*i_p(0:dim-1))) .GT. 2000000000 .AND. (1+SUM(ixyz(1:dim)*i_p(0:dim-1))) .LT. 2400000000 ) THEN
!                      WRITE (*,'(A, I2, A, I, A, I)')    'indices_DB par_rank=', par_rank, ' 1+SUM(...) ', 1+SUM(ixyz(1:dim)*i_p(0:dim-1)), '   indx_DB(..)%p(indx_DB(..)%length)%ixyz ', indx_DB(j_df,wlt_type,face_type,j)%p(indx_DB(j_df,wlt_type,face_type,j)%length)%ixyz
!                      END IF
#endif

                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_jD, iaux(nvarI_nwlt:nvarI_jD) )
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                      ixyz = ixyz_DB/2**(j_mx-j_lev)
                      j_df = iaux(nvarI_jD)
                      indx_DB(j_df,wlt_type,face_type,j)%length = indx_DB(j_df,wlt_type,face_type,j)%length + 1
                      indx_DB(j_df,wlt_type,face_type,j)%p(indx_DB(j_df,wlt_type,face_type,j)%length)%nptr => c_pointer
                      indx_DB(j_df,wlt_type,face_type,j)%p(indx_DB(j_df,wlt_type,face_type,j)%length)%i = iaux(nvarI_nwlt)
                      indx_DB(j_df,wlt_type,face_type,j)%p(indx_DB(j_df,wlt_type,face_type,j)%length)%ixyz = &
                           1+SUM(ixyz(1:dim)*i_p(0:dim-1)) ! index on j_lev level
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO

    indx_DB(1:j_mx,0:2**dim-1,:,1:j_mx)%shift = 0 ! initialization
    DO j = 1, j_lev
       DO face_type = 0, 3**dim - 1
          IF(face_type /= (3**dim-1)/2) THEN
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO j_df = 1, j_lev
                   indx_DB(j_df,wlt_type,face_type,j)%shift = Nwlt_lev(j_df,0)-Nwlt_lev(j_lev,0)
                END DO
             END DO
          END IF
       END DO
    END DO

  END SUBROUTINE indices_DB
  
  
  SUBROUTINE set_id(ixyz_loc,j,pos,loc_list)
    USE wlt_vars
    USE db_tree_vars ! pointer
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ixyz_loc(1:dim),j,pos,loc_list
    DECLARE_NODE_POINTER :: c_pointer
    INTEGER  :: ierr, id

    CALL DB_add_node (ixyz_loc,j,ierr,c_pointer,idp(pos),loc_list)
    
  END SUBROUTINE set_id
  
  
  SUBROUTINE update_DB
    USE debug_vars
    IMPLICIT NONE

    IF ( BTEST(debug_level,3) ) &
         PRINT *,'updating DB'

    CALL DB_update_DB

  END SUBROUTINE update_DB

  SUBROUTINE write_DB (u, nlocal, ilow, ihigh, j_in, JMIN, ZERO)
    USE precision
    USE wlt_trns_vars     ! indx_DB
    USE debug_vars
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ilow, ihigh, j_in
    REAL (pr), DIMENSION (1:nlocal,1:ihigh-ilow+1), INTENT (IN) :: u
    LOGICAL, INTENT(IN), OPTIONAL :: ZERO                               ! if present, treat u as zero
    INTEGER, INTENT(IN), OPTIONAL :: JMIN                               ! start from that level
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1
    
    
    INTEGER :: j_df, wlt_type, face_type, iloc
    INTEGER  :: j, i_type, jminl
    REAL (pr), DIMENSION (1:ihigh-ilow+1) :: tmp_u    ! temporal extract from u (to shut up compiler warning)
!!$    INTEGER :: ixyz(3)
    
    IF (PRESENT(ZERO)) tmp_u = 0.0_pr
    jminl = 1;
    IF (PRESENT(JMIN)) jminl = JMIN
    


    IF (.NOT.PRESENT(ZERO)) THEN


    DO j = jminl, j_in
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             DO j_df = j, j_lev
                DO i_type = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                   
#ifdef TREE_NODE_POINTER_STYLE_C
                   c_pointer = indx_DB(j_df,wlt_type,face_type,j)%p(i_type)%nptr
#elif defined TREE_NODE_POINTER_STYLE_F
                   c_pointer => indx_DB(j_df,wlt_type,face_type,j)%p(i_type)%nptr
#endif
                   
                      iloc = indx_DB(j_df,wlt_type,face_type,j)%p(i_type)%i + indx_DB(j_in,wlt_type,face_type,j)%shift
                      tmp_u = u(iloc,1:ihigh-ilow+1)
!!$                      CALL DB_get_coordinates_by_pointer (c_pointer, ixyz, j_mx)
!!$                      PRINT *, 'iloc', iloc, tmp_u, ixyz(1:dim)
                   
                   CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, tmp_u )
                END DO
             END DO
          END DO
       END DO
    END DO


    ELSE           !IF (.NOT.PRESENT(ZERO)) THEN


    DO j = jminl, j_in
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             DO j_df = j, j_lev
                DO i_type = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                   
#ifdef TREE_NODE_POINTER_STYLE_C
                   c_pointer = indx_DB(j_df,wlt_type,face_type,j)%p(i_type)%nptr
#elif defined TREE_NODE_POINTER_STYLE_F
                   c_pointer => indx_DB(j_df,wlt_type,face_type,j)%p(i_type)%nptr
#endif
                   
                   
                   CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, tmp_u )
                END DO
             END DO
          END DO
       END DO
    END DO


    END IF         !IF (.NOT.PRESENT(ZERO)) THEN




    IF ( BTEST(debug_level,3) ) &
         WRITE(*,'("Finish writing data to DB")')


  END SUBROUTINE write_DB

  SUBROUTINE read_DB (u, nlocal, ilow, ihigh, j_in)
    USE precision
    USE wlt_trns_vars     ! indx_DB
    USE debug_vars
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ilow, ihigh, j_in
    REAL (pr), DIMENSION (1:nlocal,1:ihigh-ilow+1), INTENT (INOUT) :: u
    REAL (pr), DIMENSION (1:ihigh-ilow+1) :: tmp_u    ! temporal extract from u (to shut up compiler warning)
    DECLARE_NODE_POINTER :: c_pointer

    INTEGER :: j_df, wlt_type, face_type, iloc
    INTEGER  :: j, i_type

    DO j = 1, j_in
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             DO j_df = j, j_lev
                DO i_type = 1, indx_DB(j_df,wlt_type,face_type,j)%length  

#ifdef TREE_NODE_POINTER_STYLE_C
                   c_pointer = indx_DB(j_df,wlt_type,face_type,j)%p(i_type)%nptr
#elif defined TREE_NODE_POINTER_STYLE_F
                   c_pointer => indx_DB(j_df,wlt_type,face_type,j)%p(i_type)%nptr
#endif

                   iloc = indx_DB(j_df,wlt_type,face_type,j)%p(i_type)%i + indx_DB(j_in,wlt_type,face_type,j)%shift
                   CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, tmp_u )
                   u(iloc,1:ihigh-ilow+1) = tmp_u(1:ihigh-ilow+1)
                END DO
             END DO
          END DO
       END DO
    END DO
    
    IF ( BTEST(debug_level,3) ) &
         WRITE(*,'("Finish reading data from DB")')
    
  END SUBROUTINE read_DB

  !============================================
  !       Subroutines for grid adaptaion       
  !============================================


  SUBROUTINE significant_wlt_DB (scl_local, leps, var_adapt, ilow, ihigh, j_lev_old, &
       Adp_Eps_Spatial, eps_size, &
       eps_SpatialSpace, var_adapt_eps, &
       proc_l, proc_h, in_adapt_grid)
    USE precision
    USE user_case_db
    USE wlt_vars
    USE db_tree_vars        ! pointer
    USE wlt_trns_util_mod   ! set xx
    USE additional_nodes
    USE debug_vars
    USE parallel            ! par_size
    IMPLICIT NONE
    INTEGER, INTENT(IN), OPTIONAL :: proc_l, proc_h   ! for processors [proc_l, proc_h]
    INTEGER, INTENT (IN) :: ilow, ihigh, j_lev_old
    REAL (pr), DIMENSION(1:ihigh-ilow+1), INTENT (IN) :: scl_local             ! Spatial Adaptive Epsilon
    LOGICAL, DIMENSION(1:ihigh-ilow+1), INTENT (IN) :: var_adapt
    REAL (pr),                          INTENT (IN)             :: leps             ! Spatial Adaptive Epsilon
    LOGICAL,                            INTENT (IN)             :: Adp_Eps_Spatial  ! Spatial Adaptive Epsilon
    INTEGER,                            INTENT (IN)             :: eps_size         ! Size of  eps_SpatialSpace() array
    REAL (pr), DIMENSION(1:eps_size),   INTENT (IN), OPTIONAL   :: eps_SpatialSpace ! Spatial Adaptive Epsilon
    LOGICAL, DIMENSION(1:ihigh-ilow+1), INTENT (IN), OPTIONAL   :: var_adapt_eps    ! Spatial Adaptive Epsilon
    LOGICAL, OPTIONAL :: in_adapt_grid ! called from adapt_grid
    LOGICAL :: do_in_adapt_grid

    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER :: j, inum, inum1, inum2,  ii
    INTEGER  :: id, id_in, proc
    INTEGER  :: wlt_type, face_type, lnxyz(1:dim), proc_l_, proc_h_


    !REAL (pr) :: leps_adapt_eps
    
    REAL (pr), DIMENSION(1:ihigh-ilow+1)  :: scl_leps                          ! Spatial Adaptive Epsilon
    REAL (pr), DIMENSION(1:ihigh-ilow+1)  :: scl_eps_adp                       ! Spatial Adaptive Epsilon
    INTEGER :: eps_i                                                           ! Spatial Adaptive Epsilon
    LOGICAL :: leps_Decision                                                   ! Spatial Adaptive Epsilon
    !LOGICAL, DIMENSION(1:ihigh-ilow+1)   :: var_adapt_eps                     ! Spatial Adaptive Epsilon
    !var_adapt_eps = .TRUE.
    !  Since we do not use  MODULE PDE  here  we do not have access to  n_var_adapt_eps
    !  So we need to add it as an argument to   SUBROUTINE significant_wlt_DB
    !  IS this Ok ?
    !  OR is there any way in Fortran to just have access to one variable of another MODULE

    IF(ihigh > n_var_db) THEN
       PRINT *, ''
       PRINT *, '*******************************************************************************'
       PRINT *, ' ERROR (significant_wlt_DB): ihigh  > n_var_db'
       PRINT *, ' n_var_db is set  as a parameter in [user_case].PARAMS.f90 so that'
       PRINT *, ' the u array in the db node can be statically allocated to the right length.'
       PRINT *, ' Edit [user_case].PARAMS.f90 and make n_var_db >= ', ihigh
       PRINT *, '*******************************************************************************'
       PRINT *, ''
       CALL parallel_finalize; STOP
    END IF

    do_in_adapt_grid = .TRUE.
    IF (PRESENT(in_adapt_grid)) do_in_adapt_grid = in_adapt_grid

    IF ( BTEST(debug_level,3) ) THEN
       PRINT *,'start significant_DB: leps:',leps, 'j_mx_adj=',j_mx_adj
       
       IF( Adp_Eps_Spatial ) THEN
          PRINT *, 'var_adapt_eps  (( significant_wlt_DB  ))   ::::    ',    var_adapt_eps   
          PRINT *, 'leps           (( significant_wlt_DB  ))   ::::    ',    leps   
       END IF
    END IF
    
    scl_leps(1:ihigh-ilow+1) = scl_local(1:ihigh-ilow+1) * leps                ! Spatial Adaptive Epsilon



    proc_l_ = 0
    proc_h_ = par_size-1
    IF (PRESENT(proc_l)) proc_l_ = proc_l
    IF (PRESENT(proc_h)) proc_h_ = proc_h

    inum = 0
    inum1 = 0
    inum2 = 0
    !j_lev = MAX(1,j_mn-1) !OLEG: change
    IF (do_in_adapt_grid) j_lev=1
    





    IF ( Adp_Eps_Spatial ) THEN  


       IF   ( .NOT. ANY(var_adapt_eps) ) THEN     ! ANY should be changed, I think we need a loop over each element of var_adapt_eps(..)
          IF (par_rank.EQ.0) PRINT *,' At the moment, Spatial Variable Thresholding can only be applied to all variables '
          IF (par_rank.EQ.0) PRINT *,' (neither a subset of them nor different thresholding methodologies for different variables) are Supported '
          IF (par_rank.EQ.0) PRINT *,' Exiting ...'
          CALL parallel_finalize; STOP
       END IF


    IF ( do_in_adapt_grid ) THEN

    DO proc = proc_l_, proc_h_
       DO j = 1, j_mx !O+A+AR 04.25.2011: need to set id to j> j_mx_adj
          DO wlt_type = MIN(j-1,1),2**dim - 1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
                      
                      CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, fvec(ilow:ihigh) )
                      CALL DB_get_id_by_pointer ( c_pointer, id )
                      
                      CALL DB_get_ifunction_by_pointer (c_pointer, nvarI_nwlt, nvarI_nwlt, eps_i )
                      !PRINT *, 'eps_SpatialSpace(eps_i)  (( significant_wlt_DB  ))   ::::    ',    eps_SpatialSpace(eps_i) 
                      !leps_adapt_eps = eps_SpatialSpace(eps_i)
                      !leps_adapt_eps = leps
                      !scl_eps_adp(1:ihigh-ilow+1) = scl_local(1:ihigh-ilow+1) * leps_adapt_eps
                      !eps_SpatialSpace(eps_i) = leps
                      scl_eps_adp(1:ihigh-ilow+1) = scl_local(1:ihigh-ilow+1) * eps_SpatialSpace(eps_i)
                      leps_Decision = ANY(ABS(fvec(ilow:ihigh)) >= scl_eps_adp .AND. var_adapt)
                      !leps_Decision = ANY(ABS(fvec(ilow:ihigh)) >= scl_local(1:ihigh-ilow+1)*eps_SpatialSpace(eps_i) .AND. var_adapt)
                      
                      IF (j > j_mx_adj) leps_Decision = .FALSE.
                      IF( leps_Decision) THEN                                        
                         
                            IF(BTEST(id,pos_old)) THEN
                               id_in=id !Oleg: need to come up with more systematic way of not toching other bits   !ERIC
                               id=IBSET(idp(pos_sig),pos_old)
#ifdef GFORTRAN_COMPILE
                               id=logical2int(BTEST(id_in,pos_in))*IBSET(id,pos_in)+(1-logical2int(BTEST(id_in,pos_in)))*IBCLR(id,pos_in) !ERIC
                               id=logical2int(BTEST(id_in,pos_in_old))*IBSET(id,pos_in_old)+(1-logical2int(BTEST(id_in,pos_in_old)))*IBCLR(id,pos_in_old) !ERIC
#else
                               id=BTEST(id_in,pos_in)*IBSET(id,pos_in)+(1-BTEST(id_in,pos_in))*IBCLR(id,pos_in) !ERIC
                               id=BTEST(id_in,pos_in_old)*IBSET(id,pos_in_old)+(1-BTEST(id_in,pos_in_old))*IBCLR(id,pos_in_old) !ERIC
#endif
                            ELSE
                               id = idp(pos_sig)
                            END IF
                            inum = inum +1
                            CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                            j_lev = MAX(j,j_lev)
                         
                      ELSE
                         
                            IF(BTEST(id,pos_old)) THEN


                               id_in=id !Oleg: need to come up with more systematic way of not toching other bits   !ERIC

                               id=IBSET(0,pos_old)

#ifdef GFORTRAN_COMPILE
                               id=logical2int(BTEST(id_in,pos_in))*IBSET(id,pos_in)+(1-logical2int(BTEST(id_in,pos_in)))*IBCLR(id,pos_in)    !ERIC
                               id=logical2int(BTEST(id_in,pos_in_old))*IBSET(id,pos_in_old)+(1-logical2int(BTEST(id_in,pos_in_old)))*IBCLR(id,pos_in_old)    !ERIC
#else
                               id=BTEST(id_in,pos_in)*IBSET(id,pos_in)+(1-BTEST(id_in,pos_in))*IBCLR(id,pos_in)    !ERIC
                               id=BTEST(id_in,pos_in_old)*IBSET(id,pos_in_old)+(1-BTEST(id_in,pos_in_old))*IBCLR(id,pos_in_old)    !ERIC
#endif

                            ELSE
                               id = 0
                            END IF
                            inum1 = inum1 +1
                         
                      END IF
                      
                      inum2 = inum2 +1
                      CALL DB_set_id_by_pointer ( c_pointer, id )
                      
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO


    ELSE     !  IF ( do_in_adapt_grid ) THEN    


    DO proc = proc_l_, proc_h_
       DO j = 1, j_mx !O+A+AR 04.25.2011: need to set id to j> j_mx_adj
          DO wlt_type = MIN(j-1,1),2**dim - 1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
                      
                      CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, fvec(ilow:ihigh) )
                      CALL DB_get_id_by_pointer ( c_pointer, id )
                      
                      CALL DB_get_ifunction_by_pointer (c_pointer, nvarI_nwlt, nvarI_nwlt, eps_i )
                      scl_eps_adp(1:ihigh-ilow+1) = scl_local(1:ihigh-ilow+1) * eps_SpatialSpace(eps_i)
                      leps_Decision = ANY(ABS(fvec(ilow:ihigh)) >= scl_eps_adp .AND. var_adapt)
                      
                      IF( leps_Decision) THEN                    
                            id = IBSET(id,pos_msk)
                      END IF
                      
                      inum2 = inum2 +1
                      CALL DB_set_id_by_pointer ( c_pointer, id )
                      
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO

    END IF     !  IF ( do_in_adapt_grid ) THEN    



    ELSE       !  IF ( Adp_Eps_Spatial ) THEN



    IF (do_in_adapt_grid ) THEN

    DO proc = proc_l_, proc_h_
       DO j = 1, j_mx !O+A+AR 04.25.2011: need to set id to j> j_mx_adj
          DO wlt_type = MIN(j-1,1),2**dim - 1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
                      
                      CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, fvec(ilow:ihigh) )
                      CALL DB_get_id_by_pointer ( c_pointer, id )
                      
                      leps_Decision = ANY(ABS(fvec(ilow:ihigh)) >= scl_leps .AND. var_adapt)
                      
                      IF (j > j_mx_adj) leps_Decision = .FALSE.
                      IF( leps_Decision) THEN                     
                            IF(BTEST(id,pos_old)) THEN
                               id_in=id !Oleg: need to come up with more systematic way of not toching other bits   !ERIC
                               id=IBSET(idp(pos_sig),pos_old)
#ifdef GFORTRAN_COMPILE
                               id=logical2int(BTEST(id_in,pos_in))*IBSET(id,pos_in)+(1-logical2int(BTEST(id_in,pos_in)))*IBCLR(id,pos_in)   !ERIC
                               id=logical2int(BTEST(id_in,pos_in_old))*IBSET(id,pos_in_old)+(1-logical2int(BTEST(id_in,pos_in_old)))*IBCLR(id,pos_in_old)   !ERIC
#else
                               id=BTEST(id_in,pos_in)*IBSET(id,pos_in)+(1-BTEST(id_in,pos_in))*IBCLR(id,pos_in)   !ERIC
                               id=BTEST(id_in,pos_in_old)*IBSET(id,pos_in_old)+(1-BTEST(id_in,pos_in_old))*IBCLR(id,pos_in_old)   !ERIC
#endif

                            ELSE
                               id = idp(pos_sig)
                            END IF
                            inum = inum +1
                            CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                            j_lev = MAX(j,j_lev)
                      ELSE
                            IF(BTEST(id,pos_old)) THEN
                               id_in=id  !Oleg: need to come up with more systematic way of not toching other bits   !ERIC
                               id=IBSET(0,pos_old)
#ifdef GFORTRAN_COMPILE
                               id=logical2int(BTEST(id_in,pos_in))*IBSET(id,pos_in)+(1-logical2int(BTEST(id_in,pos_in)))*IBCLR(id,pos_in)  !ERIC
                               id=logical2int(BTEST(id_in,pos_in_old))*IBSET(id,pos_in_old)+(1-logical2int(BTEST(id_in,pos_in_old)))*IBCLR(id,pos_in_old)   !ERIC
#else
                               id=BTEST(id_in,pos_in)*IBSET(id,pos_in)+(1-BTEST(id_in,pos_in))*IBCLR(id,pos_in)  !ERIC
                               id=BTEST(id_in,pos_in_old)*IBSET(id,pos_in_old)+(1-BTEST(id_in,pos_in_old))*IBCLR(id,pos_in_old)   !ERIC
#endif

                            ELSE
                               id = 0
                            END IF
                            inum1 = inum1 +1
                      END IF
                      
                      inum2 = inum2 +1
                      CALL DB_set_id_by_pointer ( c_pointer, id )
                      
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO


    ELSE       !  IF ( do_in_adapt_grid ) THEN    


    DO proc = proc_l_, proc_h_
       DO j = 1, j_mx !O+A+AR 04.25.2011: need to set id to j> j_mx_adj
          DO wlt_type = MIN(j-1,1),2**dim - 1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
                      
                      CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, fvec(ilow:ihigh) )
                      CALL DB_get_id_by_pointer ( c_pointer, id )
                      
                      leps_Decision = ANY(ABS(fvec(ilow:ihigh)) >= scl_leps .AND. var_adapt)
                      
                      IF( leps_Decision) THEN        
                            id = IBSET(id,pos_msk)
                      END IF
                      
                      inum2 = inum2 +1
                      CALL DB_set_id_by_pointer ( c_pointer, id )
                      
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO

    END IF     !  IF ( do_in_adapt_grid ) THEN    


    END IF     !  IF ( Adp_Eps_Spatial ) THEN








    
    IF (.NOT.do_in_adapt_grid) RETURN
    
#ifdef MULTIPROC
    CALL parallel_global_sum (INTEGERMAXVAL=j_lev)
#endif


    j_lev = MAX( j_mn, MIN (j_lev+1, j_mx, j_mx_adj) )
    IF (j_lev <= j_lev_old .AND. j_lev < j_additional_nodes) THEN
       j_lev = MAX(j_mn, MIN( j_lev_old+1, j_additional_nodes, j_mx, j_mx_adj))
    END IF
    IF(additional_planes_active) THEN
       IF (j_lev <= j_lev_old .AND. j_lev < j_additional_planes) THEN
          j_lev = MAX(j_mn, MIN( j_lev_old+1, j_additional_planes, j_mx, j_mx_adj))
       END IF
    END IF
    IF(additional_lines_active) THEN
       IF (j_lev <= j_lev_old .AND. j_lev < j_additional_lines) THEN
          j_lev = MAX(j_mn, MIN( j_lev_old+1, j_additional_lines, j_mx, j_mx_adj))
       END IF
    END IF
    IF(additional_points_active) THEN
       IF (j_lev <= j_lev_old .AND. j_lev < j_additional_points) THEN
          j_lev = MAX(j_mn, MIN( j_lev_old+1, j_additional_points, j_mx, j_mx_adj))
       END IF
    END IF

    IF ( BTEST(debug_level,3) ) &
         PRINT *,'finish significant_DB: ',inum,inum1,inum2


    IF (j_lev /= j_lev_old) THEN
       nxyz(1:dim)=mxyz(1:dim)*2**(j_lev-1)
       IF (ALLOCATED(xx)) DEALLOCATE(xx); ALLOCATE(xx(0:MAXVAL(nxyz),1:dim))
       IF (ALLOCATED(h)) DEALLOCATE(h); ALLOCATE(h(1:j_lev,1:dim) )
       xx=0.0_pr; h = 0.0_pr;
       CALL set_xx (xx,h,nxyz,MAXVAL(nxyz(1:dim)),j_lev)
    END IF
    
  END SUBROUTINE significant_wlt_DB
  
  !
  !************ Calculating Adjacent wavelets ***************************
  !
  ! This routine makes adjacent points true on the i_c logical mask
  ! 
  ! coef - 1D adaptive array of wlt coefficients currently active
  ! leps  - theshold
  ! nwlt - number of wavalets
  ! ij_adj(-1,0,1)   - Number of adjacent wavelets to retain in level below, current, and above 
  ! adj_type(-1,0,1) - for level below,current,above (0 - less conservative, 1 - more conservative)
  ! adj_type(-1)     - is always set to be conservative (no distiction) 
  ! j_in             -
  ! j_out            -
  ! j_mn             -
  ! j_mx             -
  !
  ! in_adapt_grid = .FALSE. <--> add adjacent (as id_msk) to id_msk of sig_list

  SUBROUTINE adjacent_wlt_DB (ij_adj, adj_type, proc_l, proc_h, in_adapt_grid)
    USE precision
    USE wlt_vars
    USE db_tree_vars        ! pointer
    USE debug_vars
    USE parallel            ! par_size
    IMPLICIT NONE
    INTEGER, DIMENSION (-1:1), INTENT(IN) :: ij_adj, adj_type
    INTEGER, INTENT(IN), OPTIONAL :: proc_l, proc_h   ! for processors [proc_l, proc_h]
    LOGICAL, INTENT(IN), OPTIONAL :: in_adapt_grid
    LOGICAL :: do_in_adapt_grid
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1
    
    INTEGER :: inum,j,step,step_adj, proc_l_, proc_h_, cproc, &
         wlt_type, face_type, i, ii, jadj, ixyz(dim), idim,   &
         id, proc, size_node, num, num_recv, &
         pos_try, &                                         ! set 'adjacent' to pos_try nodes
         pos_set, &                                         ! set 'adjacent' as pos_set
         i_p_cube(0:dim), ixyz_cube(1:dim)                  ! to set zone around the current processor's adj.
    
    INTEGER*8              :: i_p(0:dim) 

    do_in_adapt_grid = .TRUE.
    IF (PRESENT(in_adapt_grid)) do_in_adapt_grid = in_adapt_grid
    

    IF ( BTEST(debug_level,3) ) &
         PRINT *, 'start adjacent_wlt_DB'

!!$    PRINT *,'ij_adj=',ij_adj,'adj_type=',adj_type,'j_mx_adj=',j_mx_adj


    i_p(0) = 1

    proc_l_ = 0
    proc_h_ = par_size-1
    IF (PRESENT(proc_l)) proc_l_ = proc_l
    IF (PRESENT(proc_h)) proc_h_ = proc_h

    
    IF (do_in_adapt_grid) THEN
       pos_try = pos_sig; pos_set = pos_adj
    ELSE
       pos_try = pos_msk; pos_set = pos_msk
    END IF

    
    inum = 0
    DO j = 1, j_lev !O+A+AR 04.25.2011: j_mx_adj -> j_lev
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             DO proc = proc_l_, proc_h_
                !---------- this deals with the fact that on the coarsest level Alexei still has multiple wavelet families
                ixyz_wlt_DB(:) = MIN(1,j-1)*IBITS(wlt_type,ivec(:)-1,1) + (1-MIN(1,j-1))
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list_sig)
                IF(ii > 0) THEN
!!$                   PRINT *, 'type,level,facetype=',wlt_type, j, face_type,'ii=',ii
                   DO WHILE (is_ok(c_pointer))
                      CALL DB_get_id_by_pointer ( c_pointer, id )
                      
                      
                      IF (BTEST(id,pos_try)) THEN
                         inum = inum + 1
                         CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
!!$                         PRINT *, 'working pt ', ixyz_DB
                         !jadj =  1 -> level above
                         !jadj =  0 -> same level
                         !jadj = -1 -> level below
                         DO jadj = MAX(-1,1-j),MIN(1,j_lev-j)!O+A+AR 04.25.2011: j_mx_adj -> j_lev
                            step_adj = 2**(j_mx - j - jadj)
                            ixyz_shift(:) = MAX(0,-jadj)*ixyz_wlt_DB(:)*(step_adj/2)
                            ! Find previous (i_l) and next (i_h) point in each direction
                            i_l(:) = MAX(0, ixyz_DB(:)+ixyz_shift(:)-ij_adj(jadj)*step_adj)
                            i_h(:) = MIN(ixyz_DB(:)-ixyz_shift(:)+ij_adj(jadj)*step_adj, nxyz_DB(:) )
                            i_l(:) = (1-prd_DB(:))*i_l(:) + prd_DB(:)*(ixyz_DB(:)+ixyz_shift(:)-ij_adj(jadj)*step_adj)
                            i_h(:) = (1-prd_DB(:))*i_h(:) + prd_DB(:)*(ixyz_DB(:)-ixyz_shift(:)+ij_adj(jadj)*step_adj)
                            IF(adj_type(jadj) == 0) THEN ! less conservative
                               ixyz1_DB(:) = MAX(0,ABS(jadj)) * ixyz_wlt_DB(:) + &
                                    ( 1-MAX(0, ABS(jadj)) ) * ( 1 - (1 - MIN(ABS(SUM(ixyz_wlt_DB)-1),1)) * ixyz_wlt_DB(:) ) 
                               i_l(:) = ixyz_DB(:) + ( i_l(:)-ixyz_DB(:) ) * ixyz1_DB(:)
                               i_h(:) = ixyz_DB(:) + ( i_h(:)-ixyz_DB(:) ) * ixyz1_DB(:)
                               DO idim = 1,dim
                                  ixyz1_DB = ixyz_DB
                                  DO i = i_l(idim),i_h(idim),step_adj
                                     ixyz1_DB(idim) = i
                                     ixyz1_DB(:) = (1-prd_DB(:))*ixyz1_DB + prd_DB(:)*MOD(ixyz1_DB(:)+9*nxyz_DB(:),nxyz_DB(:))
                                     CALL set_id (ixyz1_DB, j_mx, pos_set, beg_list)
!!$                                     write (*,'( "add pt:", 3I4)') ixyz1_DB
                                  END DO
                               END DO
                            ELSE IF(adj_type(jadj) == 1) THEN !more conservative
                               i_p(1:dim) = (i_h-i_l)/step_adj + 1
                               DO i =1, dim
                                  i_p(i) = i_p(i-1)*i_p(i)
                               END DO
                               DO i = 1,i_p(dim)
                                  ixyz1_DB = i_l + INT(MOD(i-1,i_p(1:dim))/i_p(0:dim-1))*step_adj
                                  ixyz1_DB(:) = (1-prd_DB(:))*ixyz1_DB(:) + prd_DB(:)*MOD(ixyz1_DB(:)+9*nxyz_DB(:),nxyz_DB(:))
                                  CALL set_id (ixyz1_DB, j_mx, pos_set, beg_list)
!!$                                  write (*,'( "add pt:", 3I4)') ixyz1_DB
                               END DO
                            END IF
                         END DO
                      END IF
                      
                      
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO

!05.13.2011!  Not sure how to take  "IF(adj_type(jadj) == 0) THEN...  ELSE IF(adj_type(jadj) == 1) THEN..."   out of loop

    IF (.NOT.do_in_adapt_grid) RETURN



!!$    IF(BNDzone) THEN !--- Adding boundary points, modify this subroutine later
!!$!!!!!!  -------------- Need to add BNDzone capability  ?????????????????????????????
!!$       !Oleg - use corrected version from 2-D
!!$       PRINT *, ' Code to do BNDzone is not updated for 3D yet.'
!!$       STOP
!!$    ENDIF
    


    
    ! include all points j<= j_mn (belonging to current processor)
    ! belonging to all the processors, so we will not touch j<= j_mn in make_list_and_inform() calls ! Nov 2010
    !
    !Oleg 04.26.2010: these features is reserected - it minimizes memory for very large j_mn
    !Oleg 04.26.2010: points are only added to the processor itself and not to the boundary zone
    !
    ! Set interpolation_adj input parameter to control the interpolation zone setup at j_mn for a parallel run
    !  0  -   x    (default) adj points at j_mn are only added to the processor itself and not to the boundary zone
    !  1  -   xo    ... are added at upper-rightmost side of every adj point at j_mn belonging to the current processor
    !  2  -  oxo    ... at all sides (+1 and -1 at j_mn) from point belonging to the current processor
    !  3  -  oxoo   ... (+2 +1, -1)
    !  4  - ooxoo   ... (+2, +1, -1, -2), etc.
    ! -1  -oooxoooooooooooooooooooooooooooooooooooooo..... - all the points are added at j_mn level as adjacent
    
    step = 2**(j_mx - j_mn)
    i_p(1:dim) = INT((nxyz_DB(:)-prd_DB(:))/step) + 1
    DO i =1, dim
       i_p(i) = i_p(i-1)*i_p(i)
    END DO
    
    
    !IF (par_rank.NE.0) CALL parallel_finalize; STOP

    
#ifdef MULTIPROC
    IF (interpolation_adj.LT.0) THEN
#endif
       
       ! all the points are added at j_mn level as adjacent
       DO i = 1,i_p(dim)
          ixyz_DB = INT(MOD(i-1,i_p(1:dim))/i_p(0:dim-1))*step
          CALL set_id (ixyz_DB, j_mx, pos_set, beg_list) 
       END DO
       
#ifdef MULTIPROC
    ELSE IF (interpolation_adj.EQ.0) THEN
       ! add the point itself only
       DO i = 1,i_p(dim)
          ixyz_DB = INT(MOD(i-1,i_p(1:dim))/i_p(0:dim-1))*step
          CALL DB_get_proc_by_coordinates (ixyz_DB, j_mx, cproc)  
          IF (cproc.EQ.par_rank) CALL set_id (ixyz_DB, j_mx, pos_set, beg_list) 
       END DO

    ELSE
       ! adj points are added in a given zone around each adj: (interpolation_adj+1)/2 --- interpolation_adj/2
       i_p_cube(0) = 1
       i_p_cube(1:dim) = interpolation_adj
       DO i =1, dim
          i_p_cube(i) = i_p_cube(i-1)*i_p_cube(i)
       END DO
       
       DO i = 1,i_p(dim)
          ixyz_DB = INT(MOD(i-1,i_p(1:dim))/i_p(0:dim-1))*step
          CALL DB_get_proc_by_coordinates (ixyz_DB, j_mx, cproc)
          IF (cproc.EQ.par_rank) THEN
             DO ii = 1,i_p_cube(dim)
                ixyz_cube(1:dim) = ixyz_DB(1:dim) - (interpolation_adj/2)*step + INT(MOD(ii-1,i_p_cube(1:dim))/i_p_cube(0:dim-1))*step
                ixyz_cube(1:dim) = (1-prd(1:dim))*MIN(MAX(ixyz_cube(1:dim),0),nxyz_DB(1:dim)) + &
                     prd(1:dim)*MOD(ixyz_cube(1:dim)+9*nxyz_DB(1:dim),nxyz_DB(1:dim))
                CALL set_id (ixyz_cube, j_mx, pos_set, beg_list)
             END DO
          END IF
       END DO
       
    END IF
#endif
    
    
    IF ( BTEST(debug_level,3) ) &
         PRINT *, 'finish adjacent_wlt_DB'
    
  END SUBROUTINE adjacent_wlt_DB

  
  !
  !************ Calculating bnd_zone wavelets ***************************
  !
  SUBROUTINE bnd_zone_DB (j_out)
    USE wlt_vars            ! n_prdct
    USE db_tree_vars        ! pointer
    USE debug_vars          ! experimental_feature_stop
    USE parallel            ! par_size
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: j_out
    INTEGER :: i, j, ix, iy, iz, lx, ly, lz
    !----------------- BNDzone variables
    INTEGER :: j_bnd, jj, ii, k, m,  idim, step(1:dim), step_j, step_jj, ncheck, id, id1, num, &
         n_BNDzone, s(0:1), i_l(dim), i_h(dim), jxyz(1:dim), face(1:dim), wlt(1:dim), ZERO(1:dim), &
         ixyz(1:dim), ixyz1(1:dim), nxyz_out(1:dim), &
         i_p_cube(0:dim), ierr, face_type, wlt_type, proc  

    INTEGER*8              :: i_p(0:dim) 

    LOGICAL :: check, check1(1:dim)
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1, c_pointer2
    
    
    ! that feature is experimental, warn the user and terminate the program
    CALL experimental_feature_stop('bnd_zone, wlt_trns_mod, wavelet_3d_wrk.f90 ')
    
    
    ZERO = 0
    n_BNDzone = 2*MAX(MAXVAL(n_prdct),n_diff)+1
    nxyz_out(1:dim) = mxyz(1:dim)*2**(j_out-1)
!!$    PRINT *,'in bnd_zone: nxyz_out=',nxyz_out,'j_out=',j_out
    num = 0
    
    i_p(0) = 1
    i_p_cube(0) = 1
    DO proc = 0, par_size-1
       DO j = j_out, 1, -1
          step_j = 2**(j_out - j)
          DO i=1,dim
             i_p(i) = i_p(i-1)*(nxyz_out(i)/step_j+1-prd(i))
          END DO
          
          DO wlt_type = MIN(j-1,1),2**dim - 1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
                      
                      CALL DB_get_coordinates_by_pointer( c_pointer, ixyz )
                      ixyz = ixyz / 2**(j_mx-j_out)
                      CALL DB_get_id_by_pointer ( c_pointer, id )
                      IF((BTEST(id,pos_sig).OR.BTEST(id,pos_adj)) .AND. ixyz2j_DB(ixyz(1:dim),j_out) == j  ) THEN
                         check1 = .FALSE. !.TRUE. if point is in bnd_zone, .FALSE. otherwise
                         DO idim = 1, dim ! idim - direction
                            s(0) = ( 1 - MIN(INT(ixyz(idim)/(step_j*(n_BNDzone+1))),1) ) * ( 1 - prd(idim) )                    ! low  BNDzone 
                            s(1) = ( 1 - MIN(INT((nxyz_out(idim) - ixyz(idim)) /(step_j*(n_BNDzone+1))),1) ) * (1 - prd(idim) ) ! high BNDzone
                            i_l(idim) = MIN( 0*s(0)+ixyz(idim)*(1-s(0)), MAX(0,(nxyz_out(idim)-n_BNDzone*step_j))*s(1)+ixyz(idim)*(1-s(1)) )
                            i_h(idim) = MAX( MIN(step_j*n_BNDzone,nxyz_out(idim))*s(0)+ixyz(idim)*(1-s(0)), nxyz_out(idim)*s(1)+ixyz(idim)*(1-s(1)) )
                            check1(idim) = ANY( s(0:1) /= 0)
                         END DO
                         IF( ANY(check1(1:dim)) ) THEN
                            WHERE (.NOT.check1(1:dim) ) 
                               !  i_l(1:dim) = MIN( i_l(1:dim),ixyz(1:dim)-step_j )
                               !  i_h(1:dim) = MAX( i_h(1:dim),ixyz(1:dim)+step_j )
                               i_l(1:dim) = MIN( i_l(1:dim),0 )
                               i_h(1:dim) = MAX( i_h(1:dim),nxyz_out(1:dim)-prd(1:dim) )
                            END WHERE
                            i_l(1:dim)=(1-prd(1:dim))*MAX(ZERO(1:dim),i_l(1:dim)) + prd(1:dim)*i_l(1:dim)
                            i_h(1:dim)=(1-prd(1:dim))*MIN(nxyz_out(1:dim),i_h(1:dim)) + prd(1:dim)*i_h(1:dim)
                            i_p_cube(1:dim) = (i_h-i_l)/step_j + 1
                            DO idim =1, dim
                               i_p_cube(idim) = i_p_cube(idim-1)*i_p_cube(idim)
                            END DO
                            check = .FALSE.
                            DO m = 1,i_p_cube(dim)
                               ixyz1(1:dim) = i_l + INT(MOD(m-1,i_p_cube(1:dim))/i_p_cube(0:dim-1))*step_j
                               ixyz1(1:dim) = (1-prd(1:dim))*ixyz1(1:dim)+prd(1:dim)*MOD(ixyz1(1:dim)+9*nxyz_out(1:dim),nxyz_out(1:dim))
                               CALL DB_test_node( ixyz1(:), j_out, c_pointer1 )
                               
#ifdef TREE_NODE_POINTER_STYLE_C
                               IF (c_pointer1 /= 0) THEN           ! integer C/C++ pointer
#elif defined TREE_NODE_POINTER_STYLE_F
                               IF(ASSOCIATED(c_pointer1)) THEN ! Fortran's native pointer
#endif
                                  CALL DB_get_id_by_pointer ( c_pointer1, id1 )
                                  IF((BTEST(id1,pos_sig).OR.BTEST(id1,pos_adj)) .AND. ixyz2j_DB(ixyz1(1:dim),j_out) == j ) check = .TRUE.
                               END IF
                               
                            END DO
                            IF(check) THEN
                               DO m = 1,i_p_cube(dim)
                                  ixyz1(1:dim) = i_l + INT(MOD(m-1,i_p_cube(1:dim))/i_p_cube(0:dim-1))*step_j
                                  ixyz1(1:dim) = (1-prd(1:dim))*ixyz1(1:dim)+prd(1:dim)*MOD(ixyz1(1:dim)+9*nxyz_out(1:dim),nxyz_out(1:dim))
                                  CALL DB_add_node( ixyz1(1:dim), j_out, ierr, c_pointer1, idp(pos_adj), beg_list )
                                  num = num + 1
                               END DO
                            END IF
                         END IF
                      END IF
                      
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer2, list_sig)
                      c_pointer = c_pointer2
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO

    IF ( BTEST(debug_level,3) ) &
         PRINT *,'in bnd_zone: number of nodes added =',num
    
  END SUBROUTINE bnd_zone_DB

  !
  !************ Calculating Adjacent wavelets ***************************
  !
  SUBROUTINE zone_wlt_DB (j_out,j_zone)
    USE precision
    USE wlt_vars
    USE db_tree_vars        ! pointer
    USE debug_vars
    USE parallel            ! par_size
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: j_out,j_zone
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER :: wlt_type, face_type, proc
    INTEGER  :: i, ii, j, idim, step, id, ixyz(1:dim), &
         num1,    &          ! total number of points tested
         num2,    &          ! all points j <= j_zone
         num1p               ! ajacent points set
    LOGICAL :: check

    IF ( BTEST(debug_level,3) ) &
         PRINT *, 'starting zone_wlt_DB'

    !---------- exclude points outside of the zone ------------------

!!$    PRINT *, 'in zone_wlt_DB: j_out=',j_out, 'j_zone=',j_zone
!!$    PRINT *, 'xx=',xx, 'length(xx)=',SIZE(xx(:,1))
!!$    PRINT *, 'xyzzone=',xyzzone

    num1 = 0
    num2 = 0
    num1p = 0
    DO proc = 0, par_size-1
       DO j = 1,j_out
          DO wlt_type = MIN(1,j-1),2**dim-1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list_sig)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
                      
                      CALL DB_get_id_by_pointer ( c_pointer, id )
                      check = BTEST(id,pos_sig).OR.BTEST(id,pos_adj)
                      IF (check) THEN
                         num1 = num1 + 1
                         CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                         ixyz = ixyz / 2**(j_mx-j_out)
                         DO idim = 1, dim
                            check = check .AND. xyzzone(1,idim)<=xx(ixyz(idim),idim) .AND. xx(ixyz(idim),idim) <= xyzzone(2,idim)  !ERIC: if this is false, set to 0
                         END DO
                         IF (check) THEN
                            num1p = num1p + 1
                            !PRINT *, 'i_mask==true',ixyz
                         ELSE
                            IF (BTEST(id,pos_old)) THEN
                               id = IBSET(0,pos_old)
                            ELSE
                               id = 0
                            END IF
                            CALL DB_set_id_by_pointer ( c_pointer, id )
!!$                            PRINT *, 'set ID to',id,' at',ixyz
                         END IF
                      END IF
                      
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO

    !---------- include all points  j <= j_zone ------------------
    step = MAX(1,2**(j_mx - j_zone))
    i_p(1:dim) = INT((nxyz_DB(:)-prd_DB(:))/step) + 1
    DO i =1, dim
       i_p(i) = i_p(i-1)*i_p(i)
    END DO
    DO i = 1,i_p(dim)
       ixyz = INT(MOD(i-1,i_p(1:dim))/i_p(0:dim-1))*step
        CALL DB_get_proc_by_coordinates (ixyz, j_mx, proc)
       ixyz = ixyz / 2**(j_mx-j_out)
       IF (proc.EQ.par_rank) THEN
          check=.TRUE.
          DO idim = 1, dim
             check = check .AND. xyzzone(1,idim)<=xx(ixyz(idim),idim) .AND. xx(ixyz(idim),idim) <= xyzzone(2,idim)
          END DO
          IF(.NOT.check) THEN
             CALL set_id(ixyz,j_out,pos_adj,end_list)
             num2 = num2 + 1
          END IF
       END IF
    END DO
    
    !CALL DB_MOVE_ZERO_SIG_TO_GHO  !moves zero id from sig_list to ghost list
    
    IF ( BTEST(debug_level,3) ) THEN
       PRINT *, 'ajacent points set            =', num1p
       PRINT *, 'all points j <= j_zone        =', num2
       PRINT *, 'total number of points tested =', num1
       PRINT *, 'finish zone_wlt_DB'
    END IF
    
  END SUBROUTINE zone_wlt_DB
  

  SUBROUTINE add_plane_DB (xyz_plane,dir_plane,j_plane)
    USE precision
    USE wlt_vars
    USE db_tree_vars        ! pointer
    USE debug_vars
    USE parallel            ! par_size
    IMPLICIT NONE
    REAL (pr), DIMENSION(dim), INTENT(IN) :: xyz_plane
    INTEGER, INTENT (IN) :: dir_plane, j_plane
    INTEGER :: j_plane_loc
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER :: proc
    INTEGER  :: i, idim, step, ixyz(1:dim), ixyz_plane(1:dim)

    IF ( BTEST(debug_level,3) ) &
         PRINT *, 'starting add_plane_DB'
    j_plane_loc = MIN(j_plane,j_lev)
    step = MAX(1,2**(j_mx-j_plane_loc))
    DO idim = 1, dim
       ixyz_plane(idim) = (MINLOC( ABS(xx_DB(0:nxyz_DB(idim):step,idim) - xyz_plane(idim)), DIM = 1  ) - 1 )*step
    END DO

    !---------- include all points on the plane for  j <= j_plane ------------------
    i_p(0) = 1
    i_p(1:dim) = INT(nxyz_DB(1:dim)/step) + 1 - prd(1:dim)
    i_p(dir_plane) = 1
    DO i =1, dim
       i_p(i) = i_p(i-1)*i_p(i)
    END DO
    DO i = 1,i_p(dim)
       ixyz = INT(MOD(i-1,i_p(1:dim))/i_p(0:dim-1))*step
       ixyz(dir_plane) = ixyz_plane(dir_plane)
       CALL DB_get_proc_by_coordinates (ixyz, j_mx, proc)
       IF (proc.EQ.par_rank) THEN
          CALL set_id(ixyz,j_mx,pos_adj,end_list)
       END IF
    END DO

  END SUBROUTINE add_plane_DB

  SUBROUTINE add_line_DB (xyz_line,dir_line,j_line)
    USE precision
    USE wlt_vars
    USE db_tree_vars        ! pointer
    USE debug_vars
    USE parallel            ! par_size
    IMPLICIT NONE
    REAL (pr), DIMENSION(dim), INTENT(IN) :: xyz_line
    INTEGER, INTENT (IN) :: dir_line, j_line
    INTEGER :: j_line_loc
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER :: proc
    INTEGER  :: i, idim, step, ixyz(1:dim), ixyz_line(1:dim) 

    IF ( BTEST(debug_level,3) ) &
         PRINT *, 'starting add_line_DB'
    j_line_loc = MIN(j_line,j_lev)
    step = MAX(1,2**(j_mx-j_line_loc))
    DO idim = 1, dim
       ixyz_line(idim) = (MINLOC( ABS(xx_DB(0:nxyz_DB(idim):step,idim) - xyz_line(idim)), DIM = 1  ) - 1 )*step
    END DO

    !---------- include all points on the plane for  j <= j_plane ------------------
    i_p(0) = 1
    i_p(1:dim) = 1
    i_p(dir_line) = INT(nxyz_DB(dir_line)/step) + 1 - prd(dir_line)
    DO i =1, dim
       i_p(i) = i_p(i-1)*i_p(i)
    END DO
    DO i = 1,i_p(dim)
       ixyz = ixyz_line
       ixyz(dir_line) = INT(MOD(i-1,i_p(dir_line))/i_p(dir_line-1))*step
       CALL DB_get_proc_by_coordinates (ixyz, j_mx, proc)
       IF (proc.EQ.par_rank) THEN
          CALL set_id(ixyz,j_mx,pos_adj,end_list)
       END IF
    END DO

  END SUBROUTINE add_line_DB

  SUBROUTINE add_point_DB (xyz_point,j_point)
    USE precision
    USE wlt_vars
    USE db_tree_vars        ! pointer
    USE debug_vars
    USE parallel            ! par_size
    IMPLICIT NONE
    REAL (pr), DIMENSION(dim), INTENT(IN) :: xyz_point
    INTEGER, INTENT (IN) :: j_point
    INTEGER :: j_point_loc
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER :: proc
    INTEGER  :: i, idim, step, ixyz_point(1:dim) 

    IF ( BTEST(debug_level,3) ) &
         PRINT *, 'starting add_point_DB'

    ! Locate ixyz coordinate
    j_point_loc = MIN(j_point,j_lev)
    step = MAX(1,2**(j_mx-j_point_loc))
    DO idim = 1, dim
       ixyz_point(idim) = (MINLOC( ABS(xx_DB(0:nxyz_DB(idim):step,idim) - xyz_point(idim)), DIM = 1  ) - 1 )*step
    END DO

    !Add point
    CALL DB_get_proc_by_coordinates (ixyz_point, j_mx, proc)
    IF (proc.EQ.par_rank) THEN
       CALL set_id(ixyz_point,j_mx,pos_adj,end_list)
    END IF

  END SUBROUTINE add_point_DB

  SUBROUTINE reconstr_check_DB (wlt_fmly, trnsf_type, pos_l, pos_h, proc_l, proc_h)
    USE precision
    USE wlt_vars
    USE db_tree_vars        ! pointer
    USE debug_vars
    USE parallel            ! par_size
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: wlt_fmly, trnsf_type, pos_l, pos_h
    INTEGER, INTENT(IN), OPTIONAL :: proc_l, proc_h              ! for processors [proc_l, proc_h]
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1, c_tmp
    
    INTEGER :: j, wlt_type, face_type, list, proc, &
         proc_l_, proc_h_, cproc, id_tmp, nproc
    INTEGER :: i, ii
    INTEGER :: idim, step, step2
    INTEGER, DIMENSION(2*dim)::  ibch
    INTEGER  :: id
    
    
    !Oleg: 04/06/2006 need to fix to accomodate wlt_fmly like it was done in wrk database
    
    IF ( BTEST(debug_level,3) ) &
         PRINT *, 'starting reconstruction_check_DB'
    
    list = list_sig
    IF (pos_l == pos_gho .AND. pos_h == pos_gho) THEN
       list = list_gho
    ELSE IF (pos_l <= pos_adj .AND. pos_h == pos_gho) THEN
       list = list_all
    END IF
    
    ibch(1:2*dim) = 0
    IF(trnsf_type == 1) ibch(1:2*dim) = ibc(1:2*dim)

    
    proc_l_ = 0
    proc_h_ = par_size-1
    IF (PRESENT(proc_l)) proc_l_ = proc_l
    IF (PRESENT(proc_h)) proc_h_ = proc_h
    

    DO j = j_mx,2,-1
       step  = 2**(j_mx-j)
       step2 = 2*step
       DO wlt_type = 2**dim-1,1,-1
          DO face_type = 0, 3**dim - 1
             DO proc = proc_l_, proc_h_
                ixyz_wlt_DB(:) = IBITS(wlt_type,ivec(:)-1,1)
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
                      
                      CALL DB_get_id_by_pointer ( c_pointer, id )
                      IF(IBITS(id,pos_l,pos_h-pos_l+1) /= 0 ) THEN  
                         CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )

                         ! Find previous (i_l) and next (i_h) point in each direction
                         !--------- first goes along the lines
                         DO idim = 1,dim
                            ixyz1_DB = ixyz_DB
                            i_l(idim) = ixyz_DB(idim) &
                                 + ( lh_wlt(low_limit, predict_stage,wlt_fmly,trnsf_type,j,ixyz_DB(idim),idim) * step2 + step ) * ixyz_wlt_DB(idim)
                            i_h(idim) = ixyz_DB(idim) &
                                 + ( lh_wlt(high_limit,predict_stage,wlt_fmly,trnsf_type,j,ixyz_DB(idim),idim) * step2 + step ) * ixyz_wlt_DB(idim)
                            DO i = i_l(idim),i_h(idim),step2
                               ixyz1_DB(idim) = i
                               ixyz1_DB(:) = (1-prd_DB(:))*ixyz1_DB(:) + prd_DB(:)*MOD(ixyz1_DB(:)+9*nxyz_DB(:),nxyz_DB(:))
                               CALL set_id (ixyz1_DB, j_mx, pos_h, end_list)
                               !CALL DB_get_proc_by_coordinates (ixyz1_DB, j_mx, nproc)
                            END DO
                         END DO
                         !--------- then goes in the volume
                         i_p(1:dim) = (i_h-i_l)/step2 + 1
                         DO i =1, dim
                            i_p(i) = i_p(i-1)*i_p(i)
                         END DO
                         DO i = 1,i_p(dim)
                            ixyz1_DB = i_l + INT(MOD(i-1,i_p(1:dim))/i_p(0:dim-1))*step2
                            ixyz1_DB(:) = (1-prd_DB(:))*ixyz1_DB(:) + prd_DB(:)*MOD(ixyz1_DB(:)+9*nxyz_DB(:),nxyz_DB(:))
                            CALL set_id (ixyz1_DB, j_mx, pos_h, end_list)
                            !CALL DB_get_proc_by_coordinates (ixyz1_DB, j_mx, nproc)
                         END DO
                      END IF
                      
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO

    IF ( BTEST(debug_level,3) ) &
         PRINT *, 'finish reconstr_check_DB'

  END SUBROUTINE reconstr_check_DB

  SUBROUTINE add_ghost_DB (proc_l, proc_h)
    USE precision
    USE wlt_vars
    USE db_tree_vars       ! pointer
    USE debug_vars
    USE parallel           ! par_size
    IMPLICIT NONE
    INTEGER, INTENT(IN), OPTIONAL :: proc_l, proc_h              ! for processors [proc_l, proc_h]
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1, c_pointer_tmp

    INTEGER :: j, j_d, jj, step_jj, &
         wlt_type, face_type, &
         ii, ipm, idim, jxyz(dim), &
         id, num, tmp_i(5), id_tmp, proc_l_, proc_h_, proc
    REAL(pr) :: tmp_r(5)
    LOGICAL :: lchk
    INTEGER, PARAMETER :: list = list_sig
    
    
    INTEGER :: j_d_old             ! some could be precomputed in parallel case
#ifndef MULTIPROC
    j_d_old = -1                   ! all has to be computed at once for single processor case
#endif
    
    
    IF ( BTEST(debug_level,3) ) &
         PRINT *, 'starting add_ghost_DB','j_lev=',j_lev
    
    proc_l_ = 0
    proc_h_ = par_size-1
    IF (PRESENT(proc_l)) proc_l_ = proc_l
    IF (PRESENT(proc_h)) proc_h_ = proc_h
    
    num = 0
    DO j = 1,j_lev
       DO face_type = 0, 3**dim - 1
          DO wlt_type = MIN(1,j-1),2**dim-1
             DO proc = proc_l_, proc_h_
                
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list)
                
                IF(ii > 0) THEN
                   num = num + ii
                   
                   DO WHILE (is_ok(c_pointer))
                      
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
#ifdef MULTIPROC
                      CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_jD, nvarI_jD, j_d_old )
#endif
                      IF (j_d_old.EQ.-1) THEN
                         ! it was incomplete in add_ghost_DB_parallel_antea,
                         ! so we will compute it here
                         
!!$                      WRITE (*,'(A,2I3,A)') 'get node ->',ixyz_DB, ' f lev of d'
                         !--------------- find corresponding level of derivative
                         jxyz = j_lev+1
                         DO idim = 1,dim
                            lchk = .TRUE.
                            DO WHILE(lchk .AND. jxyz(idim) > 1)
                               jxyz(idim) = jxyz(idim) -1
                               i_l(idim) = (1-prd_DB(idim))*MAX(0,ixyz_DB(idim)-nbhd*2**(j_mx-jxyz(idim))) &
                                    + prd_DB(idim)*(ixyz_DB(idim)-nbhd*2**(j_mx-jxyz(idim)))
                               i_h(idim) = (1-prd_DB(idim))*MIN(nxyz_DB(idim),ixyz_DB(idim)+nbhd*2**(j_mx-jxyz(idim))) &
                                    + prd_DB(idim)*(ixyz_DB(idim)+nbhd*2**(j_mx-jxyz(idim)))
                               ixyz1_DB = ixyz_DB
                               DO ipm=i_l(idim),i_h(idim),2**(j_mx-jxyz(idim))
                                  ixyz1_DB(idim) = (1-prd_DB(idim))*ipm+prd_DB(idim)*MOD(ipm+9*nxyz_DB(idim),nxyz_DB(idim))
                                  ! if this point is active and this point is not the point ixyz(idim) that we are looking at
                                  CALL DB_test_node ( ixyz1_DB, j_mx, c_pointer1 )
!!$                               PRINT *, '  testing',ixyz1_DB
                                  
                                  IF( is_ok(c_pointer1) .AND. ixyz1_DB(idim) /= ixyz_DB(idim) )  THEN
                                     CALL DB_get_id_by_pointer ( c_pointer1, id )
!!$                                  PRINT *, '    id=',id
                                     IF(IBITS(id,pos_sig,pos_adj-pos_sig+1) /= 0 ) lchk = .FALSE.
                                  END IF
                                  
                               END DO
                            END DO
                         END DO
                         j_d = MAXVAL(jxyz(:))
!!$                      PRINT *, ' j_d=', j_d
#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_set_ifunction_by_pointer( c_pointer, nvarI_jD, nvarI_jD, j_d ) ! setting integer in DB to correspond to derivative level
#elif defined TREE_NODE_POINTER_STYLE_F
                         c_pointer%ival( nvarI_jD ) = j_d
#endif
                      ELSE
                         ! as for the others j_d, they have been computed inside
                         ! add_ghost_DB_parallel_antea
                         j_d = j_d_old
                      END IF
                      
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO


#ifdef MULTIPROC
    !O+AR 06.21.2011: begin changes to make it consistent with adapt_grid
    ! delete nodes marked as from other processors from link lists and db
    CALL DB_clean_other_proc_nodes
    !O+AR 06.21.2011: end changes to make it consistent with adapt_grid 
#endif


    num = 0
    DO j = 1,j_lev
       DO face_type = 0, 3**dim - 1
          DO wlt_type = MIN(1,j-1),2**dim-1
             DO proc = proc_l_, proc_h_
                
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list)
                
                IF(ii > 0) THEN
                   num = num + ii
                   
                   DO WHILE (is_ok(c_pointer))
                      
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )

                      CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_jD, nvarI_jD, j_d )

                      DO jj = j, j_d  
                         step_jj  = 2**(j_mx-jj)
                         DO idim = 1, dim
                            ixyz1_DB = ixyz_DB
                            DO ipm = MINVAL(lh_diff(:,1:2,low_limit ,jj,ixyz_DB(idim),idim)),MAXVAL(lh_diff(:,1:2,high_limit,jj,ixyz_DB(idim),idim))
                               ixyz1_DB(idim) = (1-prd_DB(idim))*(ixyz_DB(idim)+ipm*step_jj) &
                                    + prd_DB(idim)*MOD(ixyz_DB(idim)+ipm*step_jj+9*nxyz_DB(idim),nxyz_DB(idim))
                               
!!$                            IF (ixyz1_DB(1).EQ.0.AND.ixyz1_DB(2).EQ.15) THEN
!!$                               PRINT *,'set_id(gho) to',ixyz1_DB,'of',ixyz_DB
!!$                               CALL DB_test_node ( ixyz1_DB, j_mx, c_pointer1 )
!!$                               id_tmp=-1
!!$                               IF (is_ok(c_pointer1)) &
!!$                                    CALL DB_get_id_by_pointer (c_pointer1, id_tmp)
!!$                               PRINT *, 'c_pointer,id',c_pointer1,id_tmp
!!$                            END IF
                               CALL set_id(ixyz1_DB,j_mx,pos_gho,beg_list)
!!$                            IF (ixyz1_DB(1).EQ.0.AND.ixyz1_DB(2).EQ.15) THEN
!!$                               CALL DB_test_node ( ixyz1_DB, j_mx, c_pointer1 )
!!$                               CALL db1(c_pointer1)
!!$                               CALL parallel_finalize; STOP
!!$                            END IF
                            END DO
                         END DO
                      END DO
                      
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO
    
    IF ( BTEST(debug_level,3) ) THEN
       PRINT *, '# of set ifunctions:', num
       PRINT *, 'finish add_ghost_DB'
    END IF
        
  END SUBROUTINE add_ghost_DB

  !----------------------------------------------------------------------------------
#ifdef MULTIPROC
  ! bring IDs of the required nodes to current processor (prepare for add_ghost_DB)
  SUBROUTINE add_ghost_DB_parallel_antea ( proc_l, proc_h)
    USE precision
    USE wlt_vars
    USE debug_vars
    USE parallel           ! par_size
    IMPLICIT NONE
    INTEGER, INTENT(IN), OPTIONAL :: proc_l, proc_h              ! for processors [proc_l, proc_h]
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1, c_pointer2

    INTEGER, PARAMETER :: list = list_sig, tmp_mask_size = 1
    LOGICAL, PARAMETER :: tmp_mask(tmp_mask_size) = .TRUE.
    INTEGER :: j, j_d, jj, step_jj, ierr,  &
         wlt_type, face_type, cproc, &
         ii, ipm, idim, jxyz(dim), id, proc_l_, proc_h_, proc
    
    INTEGER  :: tmp_i(5)
    REAL(pr) :: tmp_r(5)
    LOGICAL :: lchk, incomplete_j_d

    proc_l_ = 0
    proc_h_ = par_size-1
    IF (PRESENT(proc_l)) proc_l_ = proc_l
    IF (PRESENT(proc_h)) proc_h_ = proc_h
    
    DO j = 1,j_lev
       DO face_type = 0, 3**dim - 1
          DO wlt_type = MIN(1,j-1),2**dim-1
          DO proc = proc_l_, proc_h_

             CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list)
             IF(ii > 0) THEN
                
                DO WHILE (is_ok(c_pointer))
                   
                   CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                   ! if no points from other processors required for j_d calculation
                   ! the marker will remain false
                   incomplete_j_d = .FALSE.
                   
!!$                   WRITE (*,'(A,2I3,A)') 'get node ->',ixyz_DB, ' f lev of d'
                   !--------------- find corresponding level of derivative
                   jxyz = j_lev+1
                   DO idim = 1,dim
                      lchk = .TRUE.
                      DO WHILE(lchk .AND. jxyz(idim) > 1)
                         jxyz(idim) = jxyz(idim) -1
                         i_l(idim) = (1-prd_DB(idim))*MAX(0,ixyz_DB(idim)-nbhd*2**(j_mx-jxyz(idim))) &
                              + prd_DB(idim)*(ixyz_DB(idim)-nbhd*2**(j_mx-jxyz(idim)))
                         i_h(idim) = (1-prd_DB(idim))*MIN(nxyz_DB(idim),ixyz_DB(idim)+nbhd*2**(j_mx-jxyz(idim))) &
                              + prd_DB(idim)*(ixyz_DB(idim)+nbhd*2**(j_mx-jxyz(idim)))
                         ixyz1_DB = ixyz_DB
                         DO ipm=i_l(idim),i_h(idim),2**(j_mx-jxyz(idim))
                            ixyz1_DB(idim) = (1-prd_DB(idim))*ipm+prd_DB(idim)*MOD(ipm+9*nxyz_DB(idim),nxyz_DB(idim))
                            
                            CALL DB_get_proc_by_coordinates( ixyz1_DB, j_mx, cproc )
                            IF (cproc.NE.par_rank) THEN
                               ! we need to test that node, so add it to the list of the nodes from other processors
                               ! (as amr) so we will request its ID later and correct the list accordingly
                               CALL DB_add_node( ixyz1_DB, j_mx, ierr, c_pointer2, idp(pos_amr), beg_list )
!!$                               IF (par_rank.EQ.0) PRINT *, 'added amr',ixyz1_DB
                               ! set incompleteness marker
                               incomplete_j_d = .TRUE.
                            ELSE
                               ! if this point is active and this point is not the point ixyz(idim) that we are looking at
                               CALL DB_test_node ( ixyz1_DB, j_mx, c_pointer1 )
!!$                               PRINT *, '  testing',ixyz1_DB
                               IF( is_ok(c_pointer1) .AND. ixyz1_DB(idim) /= ixyz_DB(idim) )  THEN
                                  CALL DB_get_id_by_pointer ( c_pointer1, id )
!!$                                  PRINT *, '    id=',id
                                  IF(IBITS(id,pos_sig,pos_adj-pos_sig+1) /= 0 ) lchk = .FALSE.
                               END IF
                            END IF
                            
                         END DO
                      END DO
                   END DO
                   IF (incomplete_j_d) THEN
                      ! j_d can not be computed locally, so we will wait till the nodes
                      ! from other processors are delivered
                      j_d = -1
!!$                      PRINT *, '!-- incomplete j_d for',ixyz_DB,'at', par_rank
                   ELSE
                      ! if j_d has been computed we will add
                      ! the required ghosts (some of them may belong to other processors)
                      j_d = MIN(MAXVAL(jxyz(:)),j_mx) !OLEG 04.11.2011: safety check, the derivative can not be at eh level higher than j_mx
!!$                      PRINT *, 'complete j_d=', j_d,'for',ixyz_DB,'at', par_rank
                   END IF
#ifdef TREE_NODE_POINTER_STYLE_C
                   CALL DB_set_ifunction_by_pointer( c_pointer, nvarI_jD, nvarI_jD, j_d ) ! setting integer in DB to correspond to derivative level
                   CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list)
                   c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                   c_pointer%ival( nvarI_jD ) = j_d
                   CALL DB_get_next_type_level_node (c_pointer)
#endif
                   
                END DO
                
             END IF
          END DO
          END DO
       END DO
    END DO
    
!!$    PRINT *, par_rank,'$$2'
!!$    ixyz1_DB(1)=0;ixyz1_DB(2)=15
!!$    CALL DB_test_node ( ixyz1_DB, j_mx, c_pointer1 )
!!$    IF (is_ok(c_pointer1)) CALL db1(c_pointer1)

    ! get IDs of the nodes added as amr from other processors (to complete j_d calculations)
    ! CALL make_list_and_request( tmp_mask, tmp_mask_size, list_gho, j_lev, IDMODE=.TRUE. ) SEPT 2010
    CALL make_list_and_request( tmp_mask, tmp_mask_size, list_gho, j_mx, IDMODE=.TRUE. ) !OLEG 04.11.2011: derivatives can not be at the level higher than j_lev,  corrected

!!$    PRINT *, par_rank,'$$3'
!!$    ixyz1_DB(1)=0;ixyz1_DB(2)=15
!!$    CALL DB_test_node ( ixyz1_DB, j_mx, c_pointer1 )
!!$    IF (is_ok(c_pointer1)) CALL db1(c_pointer1)

  END SUBROUTINE add_ghost_DB_parallel_antea
  
  ! synchronize ghosts and clean nodes marked as from other processors
  SUBROUTINE add_ghost_DB_parallel_postea( CLEAN )
    USE precision
    USE wlt_vars
    USE debug_vars
    USE parallel           ! par_size
    IMPLICIT NONE
    
    LOGICAL, INTENT(IN), OPTIONAL :: CLEAN ! clean other processor lists, TRUE by default
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1, c_pointer_tmp
    
    INTEGER, PARAMETER :: list = list_all ! new ghosts may present in any list
    INTEGER :: i, j, j_d, jj, step_jj, &
         wlt_type, face_type, proc, &
         ii, ipm, idim, jxyz(dim), ixyz(dim), &
         id, tmp_i(5), size_node, num, num_recv, maxlevel 
    
    REAL(pr) :: tmp_r(5)
    LOGICAL :: lchk, do_clean
    
    INTEGER*8              :: i_p(0:dim)  
    INTEGER*8, ALLOCATABLE :: nodebuffer(:)             ! store 1D node index  
    INTEGER*8, POINTER     :: nodebuffer_recv(:)                               
    
    do_clean = .TRUE.
    IF (PRESENT( CLEAN )) do_clean = CLEAN
    maxlevel = j_mx

    ! count ghost nodes to send to the other processors
    procbuffer(0:par_size-1) = 0
    DO proc = 0, par_size-1
       IF (proc.NE.par_rank) THEN
          DO j = 1, maxlevel
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list)
                   IF(ii > 0) THEN
                      DO WHILE (is_ok(c_pointer))
                         CALL DB_get_id_by_pointer (c_pointer, id)
                         IF (BTEST(id,pos_gho)) &
                              procbuffer(proc) = procbuffer(proc) + 1
#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                         c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                         CALL DB_get_next_type_level_node (c_pointer)
#endif
                      END DO
                   END IF
                END DO
             END DO
          END DO
       END IF
    END DO
    ! allocate space and write 1D global index for ghost nodes to send
    size_node = SUM( procbuffer(0:par_size-1) )
    ALLOCATE( nodebuffer(size_node) )
    i_p(0) = 1
    DO j=1,dim
       i_p(j) = i_p(j-1)*(mxyz(j)*2**(j_mx-1) + 1)
    END DO
    num = 0
    DO proc = 0, par_size-1
       IF (proc.NE.par_rank) THEN
          DO j = 1, maxlevel
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list)
                   IF(ii > 0) THEN
                      DO WHILE (is_ok(c_pointer))
                         CALL DB_get_id_by_pointer (c_pointer, id)
                         IF (BTEST(id,pos_gho)) THEN
                            num = num + 1
                            CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                            nodebuffer(num) = 1+SUM(ixyz(1:dim)*i_p(0:dim-1))
!!$                            IF (ixyz(1).EQ.0.AND.ixyz(2).EQ.15) THEN
!!$                               PRINT *, '@@ ixyz=',ixyz,'index=',nodebuffer(num)
!!$                            END IF
!!$                            PRINT *, 'back=', INT(MOD(nodebuffer(num)-1,i_p(1:dim))/i_p(0:dim-1))
                         END IF
#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                         c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                         CALL DB_get_next_type_level_node (c_pointer)
#endif
                      END DO
                   END IF
                END DO
             END DO
          END DO
       END IF
    END DO
!!$    PRINT *, 'proc',par_rank,'size=',num,'procbuffer=',procbuffer
    ! transfer the data
    ! (nodebuffer_recv(:) will be allocated inside)
    CALL parallel_comm_adj (nodebuffer, procbuffer, num, nodebuffer_recv, num_recv)
    ! set ID for the obtained nodes
    DO i = 1, num_recv
       ixyz(1:dim) = INT(MOD(nodebuffer_recv(i)-1,i_p(1:dim))/i_p(0:dim-1))
!!$       PRINT *, nodebuffer_recv(i), ixyz(1:dim)
       CALL set_id( ixyz, j_mx, pos_gho, beg_list )
    END DO
    ! clean the buffers
    IF (num_recv.NE.0) DEALLOCATE( nodebuffer_recv )
    DEALLOCATE( nodebuffer ) 
    
    
    IF (do_clean) &
         ! clean nodes marked as from other processors
         CALL DB_clean_other_proc_nodes
    
  END SUBROUTINE add_ghost_DB_parallel_postea
#endif
  !----------------------------------------------------------------------------------
  
  SUBROUTINE count_DB( OUTPUT, MAXLIST, FILE, VERB )
    USE precision
    USE wlt_vars
    USE sizes
    USE db_tree_vars        ! pointer
    USE parallel            ! par_size
    USE debug_vars
    IMPLICIT NONE
    LOGICAL, INTENT(IN), OPTIONAL :: OUTPUT                  ! if TRUE(default), print output
    INTEGER, INTENT(IN), OPTIONAL :: MAXLIST                 ! maximum list number to print
    INTEGER, INTENT(IN), OPTIONAL :: FILE                    ! output to file unit
    !INTEGER, INTENT(IN), OPTIONAL :: PROC                    ! print for that processor only
    LOGICAL, INTENT(IN), OPTIONAL :: VERB                    ! print all nodes
    LOGICAL :: DO_OUTPUT, do_file
    INTEGER :: maxlist_, itmp
    REAL(pr) :: rtmp
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER, PARAMETER :: ML=3
    INTEGER :: ii,j,inum,inum1,inum2, ixyz(dim), &
         i_total, &    ! total number of nodes in the list
         inum4, &
         inum5, &
         i_tree, &     ! significant, ghost, or adjacent
         i_new,  &     ! new points (without pos_old flag set)
         i_old,  &     ! old points (with pos_old flag set)
         id,     &
         list , &
         wlt_type, &
         face_type, &
         proc, proc_l, proc_h, &
         ig_sig(ML), ig_adj(ML), ig_gho(ML), &   ! sum across all
         ig_adjonly(ML), ig_ghoonly(ML), &       ! the processors
         ig_old(ML), ig_new(ML), &               ! (for each link-list)
         total_this, total_others                ! total number of nodes on the processor
    
    DO_OUTPUT = .TRUE.                                      ! set default value for DO_OUTPUT
    IF ( PRESENT(OUTPUT) ) DO_OUTPUT = OUTPUT
    maxlist_ = list_all
    IF (PRESENT(MAXLIST)) maxlist_ = MAXLIST
    do_file = .FALSE.
    IF (PRESENT(FILE)) do_file = .TRUE.
    
    proc_l = 0                                 ! default - statistics for all processor nodes
    proc_h = par_size-1                        ! ...
    IF (.NOT.DO_OUTPUT) THEN                   ! this is to compute number of ghosts
       proc_l = par_rank                       ! (used in debugging from main)
       proc_h = par_rank
    END IF

    total_this = 0
    total_others = 0
    
    DO proc = proc_l, proc_h
       DO list = list_sig,maxlist_
          inum = 0
          inum1 = 0
          inum2 = 0
          i_total = 0
          inum4 = 0
          inum5 = 0
          i_tree = 0
          i_new = 0; i_old = 0;
          DO j = 1, j_mx
             DO wlt_type = MIN(j-1,1),2**dim-1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list)
                   IF(ii > 0) THEN
                      !PRINT *, wlt_type,j,face_type,ii
                      
                      DO WHILE (is_ok(c_pointer))

                         CALL DB_get_id_by_pointer ( c_pointer, id )
                         
                         IF (PRESENT(VERB)) THEN
                            CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                            CALL DB_get_function_by_pointer (c_pointer,1,1,rtmp)
                            CALL DB_get_ifunction_by_pointer (c_pointer,1,1,itmp)
                            
                            WRITE (UNIT=FILE, FMT='(A,'//CHAR(ICHAR('0')+dim)//'I4,A,4I1,A,E12.5)') &
                                 'ixyz=', ixyz, ', id= ', &
                                 IBITS(id,3,1),IBITS(id,2,1),IBITS(id,1,1),IBITS(id,0,1), &
                                 ', f(1)=',rtmp
                         END IF
                         
                         IF(BTEST(id,pos_sig)) inum  = inum  + 1
                         IF(BTEST(id,pos_adj)) inum1 = inum1 + 1
                         IF(BTEST(id,pos_gho)) inum2 = inum2 + 1
                         i_total = i_total + 1
                         IF(BTEST(id,pos_adj) .AND. .NOT.BTEST(id,pos_sig) ) inum4 = inum4 + 1
                         IF(BTEST(id,pos_gho) .AND. .NOT.(BTEST(id,pos_sig) .OR. BTEST(id,pos_adj))  ) inum5 = inum5 + 1
                         IF(BTEST(id,pos_gho) .OR. BTEST(id,pos_sig) .OR. BTEST(id,pos_adj)  ) i_tree = i_tree + 1
                         IF (BTEST(id,pos_old)) THEN
                            i_old = i_old + 1
                         ELSE
                            i_new = i_new + 1
                         END IF
                         
#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list)
                         c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                         CALL DB_get_next_type_level_node (c_pointer)
#endif
                      END DO
                      
                   END IF
                END DO
             END DO
          END DO

          IF (proc.EQ.par_rank) THEN
             total_this = total_this + i_total
          ELSE
             total_others = total_others + i_total
          END IF

          IF (DO_OUTPUT) THEN
             IF(list == list_sig) THEN
                IF (do_file) THEN
                   WRITE( UNIT=FILE, FMT='("DB info: list_sig, proc=",I8)') proc
                ELSE
                   WRITE( *, '("DB info: list_sig, proc=",I8)') proc
                END IF
             ELSE IF(list == list_gho) THEN
                IF (do_file) THEN
                   WRITE( UNIT=FILE, FMT='("DB info: list_gho, proc=",I8)') proc
                ELSE
                   WRITE( *, '("DB info: list_gho, proc=",I8)') proc
                END IF
             ELSE
                IF (do_file) THEN
                   WRITE( UNIT=FILE, FMT='("DB info: list_all, proc=",I8)') proc
                ELSE
                   WRITE( *, '("DB info: list_all, proc=",I8)') proc
                END IF
             END IF
             IF (do_file) THEN
                IF (inum.NE.0.OR.inum1.NE.0.OR.inum2.NE.0.OR.i_tree.NE.0.OR.i_total.NE.0.OR.inum4.NE.0.OR.inum5.NE.0.OR.i_old.NE.0.OR.i_new.NE.0) THEN
                   WRITE( UNIT=FILE, FMT='(" sig=",I8,", adj=",I8,", gho=",I8,/,", tree=",I8,", tot=",I8,", adj_only=",I8,", gho_only=",I8)') &
                        inum, inum1, inum2, i_tree, i_total, inum4, inum5
                   WRITE( UNIT=FILE, FMT='(" old = ",I8,", new = ",I8)') i_old, i_new
                END IF
             ELSE
                WRITE( *, '("Nsig=",I8," Nadj=",I8," Ngho=",I8,/,"Ntree=",I8," Ntot=",I8," Nadj_only=",I8," Ngho_only=",I8)') &
                     inum, inum1, inum2, i_tree, i_total, inum4, inum5
                WRITE( *, '("old = ",I8,", new = ",I8)') i_old, i_new
             END IF
          END IF
          IF (proc.EQ.par_rank) THEN
             ig_sig(list) = inum
             ig_adj(list) = inum1
             ig_gho(list) = inum2
             ig_adjonly(list) = inum4
             ig_ghoonly(list) = inum5
             ig_old(list) = i_old
             ig_new(list) = i_new
          END IF
       END DO
    END DO
    
    nwlt_p_ghost = i_total !store total # total active wavelets plus ghost points
    
#ifdef MULTIPROC
    IF (par_size.GT.1.AND.do_file) THEN
       DO list = list_sig,maxlist_
          CALL parallel_global_sum (INTEGER=ig_sig(list))
          CALL parallel_global_sum (INTEGER=ig_adj(list))
          CALL parallel_global_sum (INTEGER=ig_gho(list))
          CALL parallel_global_sum (INTEGER=ig_adjonly(list))
          CALL parallel_global_sum (INTEGER=ig_ghoonly(list))
          CALL parallel_global_sum (INTEGER=ig_old(list))
          CALL parallel_global_sum (INTEGER=ig_new(list))
       END DO
       WRITE( UNIT=FILE, FMT='(" +--list_sig-------------------------------------------")')
       WRITE( UNIT=FILE, FMT='(" |  sig=",I8,", adj=",I8,", gho=",I8,/," |  old =",I8,", new=",I8,", adj_only=",I8,", gho_only=",I8)') &
            ig_sig(1), ig_adj(1), ig_gho(1), ig_old(1), ig_new(1), ig_adjonly(1), ig_ghoonly(1)
       WRITE( UNIT=FILE, FMT='(" +--list_gho-------------------------------------------")')
       WRITE( UNIT=FILE, FMT='(" |  sig=",I8,", adj=",I8,", gho=",I8,/," |  old =",I8,", new=",I8,", adj_only=",I8,", gho_only=",I8)') &
            ig_sig(2), ig_adj(2), ig_gho(2), ig_old(2), ig_new(2), ig_adjonly(2), ig_ghoonly(2)
       WRITE( UNIT=FILE, FMT='(" +-----------------------------------------------------")')   
    END IF
    IF (debug_level.GT.0) PRINT *, '#$ proc/this/others = ', par_rank, total_this, total_others
    CALL parallel_global_sum (INTEGER=total_this)
    CALL parallel_global_sum (INTEGER=total_others)
    IF (debug_level.GT.0) PRINT *, '#$ all /this/others = ', total_this, total_others
#endif
    
  END SUBROUTINE count_DB
    
  SUBROUTINE count_DB_InternalBoundary( OUTPUT, FILE, VERB )
    USE precision
    USE wlt_vars
    USE sizes
    USE db_tree_vars        ! pointer
    USE parallel            ! par_size
    USE debug_vars
    IMPLICIT NONE
    LOGICAL, INTENT(IN), OPTIONAL :: OUTPUT                  ! if TRUE(default), print output
    INTEGER, INTENT(IN), OPTIONAL :: FILE                    ! output to file unit
    LOGICAL, INTENT(IN), OPTIONAL :: VERB                    ! print all nodes
    LOGICAL :: DO_OUTPUT, do_file
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER :: ii, i, j, &
         iSig_I, &
         iSig_B, &
         iGho_I, &
         iGho_B, &
         iAdj_I, &
         iAdj_B, &
         iAdjOnly_I, & 
         iAdjOnly_B, &
         iGhoOnly_I, &
         iGhoOnly_B, &         
         iSig, &
         iAdj, &
         iGho, &
         iAdjOnly, &
         iGhoOnly, &
         i_total, &    ! total number of nodes in the list
         i_tree, &     ! significant, ghost, or adjacent
         i_new,  &     ! new points (without pos_old flag set)
         i_old,  &     ! old points (with pos_old flag set)
         id,     &
         list , &
         wlt_type, &
         face_type, &
         proc, proc_l, proc_h
         
    INTEGER      :: io_status
    CHARACTER(8) :: name
    REAL(pr)     :: counter_all_proc(1:10*par_size)      
    
    
    DO_OUTPUT = .TRUE.                                      ! set default value for DO_OUTPUT
    IF ( PRESENT(OUTPUT) ) DO_OUTPUT = OUTPUT

    do_file = .FALSE.
    IF (PRESENT(FILE)) do_file = .TRUE.
    
    proc_l = 0                                 ! default - statistics for all processor nodes
    proc_h = par_size-1                        ! ...
    IF (.NOT.DO_OUTPUT) THEN                   ! this is to compute number of ghosts
       proc_l = par_rank                       ! (used in debugging from main)
       proc_h = par_rank
    END IF

    
       iSig_I = 0
       iSig_B = 0
       iGho_I = 0
       iGho_B = 0
       iAdj_I = 0
       iAdj_B = 0
       iAdjOnly_I = 0
       iAdjOnly_B = 0       
       iGhoOnly_I = 0
       iGhoOnly_B = 0
          
       iSig = 0
       iAdj = 0
       iGho = 0
       iAdjOnly = 0
       iGhoOnly = 0

       i_tree = 0
       i_new  = 0
       i_old  = 0;


    DO proc = proc_l, proc_h
       DO j = 1, j_mx
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list_all)
                IF(ii > 0) THEN
                   !PRINT *, wlt_type,j,face_type,ii
                      
                   DO WHILE (is_ok(c_pointer))

                      CALL DB_get_id_by_pointer ( c_pointer, id )
                         
                         
                      IF(BTEST(id,pos_sig).OR.BTEST(id,pos_adj)) THEN
                                                    iSig   = iSig    + 1
                         IF (proc.EQ.par_rank) THEN
                                                    iSig_I = iSig_I  + 1
                         ELSE
                                                    iSig_B = iSig_B  + 1
                         END IF
                      END IF

!                     IF(BTEST(id,pos_adj)) THEN
!                                                   iAdj   = iAdj    + 1
!                        IF (proc.EQ.par_rank) THEN
!                                                   iAdj_I = iAdj_I  + 1
!                        ELSE
!                                                   iAdj_B = iAdj_B  + 1
!                        END IF
!                     END IF

                     !IF(BTEST(id,pos_gho)) THEN
                                                    iGho   = iGho    + 1
                         IF (proc.EQ.par_rank) THEN
                                                    iGho_I = iGho_I  + 1
                         ELSE
                                                    iGho_B = iGho_B  + 1
                         END IF
                     !END IF

                      i_total = i_total + 1

!                     IF(BTEST(id,pos_adj) .AND. .NOT.BTEST(id,pos_sig) ) THEN    
!                                                                       iAdjOnly   = iAdjOnly    + 1
!                        IF (proc.EQ.par_rank) THEN
!                                                                       iAdjOnly_I = iAdjOnly_I  + 1
!                        ELSE
!                                                                       iAdjOnly_B = iAdjOnly_B  + 1
!                        END IF
!                     END IF
                     
                      IF(BTEST(id,pos_gho) .AND. .NOT.(BTEST(id,pos_sig) .OR. BTEST(id,pos_adj))  ) THEN
                                                                                                   iGhoOnly   = iGhoOnly    + 1
                         IF (proc.EQ.par_rank) THEN
                                                                                                   iGhoOnly_I = iGhoOnly_I  + 1
                         ELSE
                                                                                                   iGhoOnly_B = iGhoOnly_B  + 1
                         END IF
                      END IF
                      
                      IF(BTEST(id,pos_gho) .OR. BTEST(id,pos_sig) .OR. BTEST(id,pos_adj)  )        i_tree   = i_tree   + 1

                      IF (BTEST(id,pos_old)) THEN
                         i_old = i_old + 1
                      ELSE
                         i_new = i_new + 1
                      END IF
                         
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list_all)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                      
                END IF
             END DO
          END DO
       END DO
    END DO


    IF (DO_OUTPUT) THEN
       IF (do_file) THEN

          counter_all_proc(1)  = 1.0_pr* nwlt
          counter_all_proc(2)  = 1.0_pr* iSig
          counter_all_proc(3)  = 1.0_pr* iSig_I
          counter_all_proc(4)  = 1.0_pr* iSig_B
          counter_all_proc(5)  = 1.0_pr* iGho
          counter_all_proc(6)  = 1.0_pr* iGho_I
          counter_all_proc(7)  = 1.0_pr* iGho_B
          counter_all_proc(8)  = 1.0_pr* iGhoOnly
          counter_all_proc(9)  = 1.0_pr* iGhoOnly_I
          counter_all_proc(10) = 1.0_pr* iGhoOnly_B
          CALL parallel_gather( counter_all_proc, counter_all_proc, 10 )

   
          IF ( par_rank.EQ.0 ) THEN
             OPEN (UNIT=FILE, FILE='count_DB_InternalBoundary.log',  FORM='formatted', STATUS='UNKNOWN', POSITION='append', IOSTAT=io_status)

             IF ( first_call_of_DBIB ) THEN
                WRITE (UNIT=FILE, ADVANCE='NO', FMT='("% NWLT_Total")') 
                DO i=0, par_size-1
                   WRITE(name ,FMT='( i5 )' ) i
                   WRITE (UNIT=FILE, ADVANCE='NO', FMT='(",  [pr=", A, "]  NWLT")') TRIM(ADJUSTL(name))
                   WRITE (UNIT=FILE, ADVANCE='NO', FMT='(",  iSig,  iSig_I,  iSig_B, iGho, iGho_I, iGho_B, iGhoOnly, iGhoOnly_I, iGhoOnly_B")')
                END DO
                WRITE (UNIT=FILE, FMT='(" ")')
                first_call_of_DBIB = .FALSE.
             END IF

             WRITE (UNIT=FILE, ADVANCE='NO', FMT='(i10,1x)') nwlt_global
            
             DO i=0, par_size-1
                WRITE (UNIT=FILE, ADVANCE='NO', FMT='(10(i10,1x))') INT(counter_all_proc(1+10*i:10+10*i))
             END DO

             WRITE (UNIT=FILE, ADVANCE='YES', FMT='(1x)')
             CLOSE (FILE)                           
          END IF

       ELSE
          WRITE( *, '("DB info: list_all, proc=",I8,"nwlt=",I8," Nsig=",I8," Nsig_I=",I8," Nsig_B=",I8," Ngho=",I8," Ngho_I=",I8," Ngho_B=",I8," Ngho_only=",I8," Ngho_only_I=",I8," Ngho_only_B=",I8,"old = ",I8," new = ",I8)') &
                       par_rank, nwlt, iSig,  iSig_I,  iSig_B, iGho, iGho_I, iGho_B, iGhoOnly, iGhoOnly_I, iGhoOnly_B, i_old, i_new
       END IF
    END IF    
   
  END SUBROUTINE count_DB_InternalBoundary  
  
  SUBROUTINE clean_DB( list, Rvec_clean, Ivec_clean,  proc_l, proc_h )
    USE precision
    USE wlt_vars
    USE debug_vars
    USE db_tree_vars        ! pointer
    USE parallel            ! par_size
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: list
    LOGICAL, INTENT(IN) :: Rvec_clean,Ivec_clean
    INTEGER, INTENT(IN), OPTIONAL :: proc_l, proc_h ! for processors [proc_l, proc_h]
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER :: ii,j
    INTEGER :: wlt_type, face_type, proc, proc_l_, proc_h_
    REAL (pr), DIMENSION (1:NvecR_DB) :: u_clean
    INTEGER, DIMENSION (1:NvecI_DB) :: i_clean

    ! set processor limits
    proc_l_ = 0
    proc_h_ = par_size-1
    IF (PRESENT(proc_l).AND.PRESENT(proc_h)) THEN
       proc_l_ = proc_l
       proc_h_ = proc_h
    END IF
    
    u_clean = 0.0_pr
    i_clean = 0
    DO proc = proc_l_, proc_h_
       DO j = 1, j_mx
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                      IF(Rvec_clean)  CALL DB_set_function_by_pointer( c_pointer, 1, NvecR_DB, u_clean )
                      IF(Ivec_clean) CALL DB_set_ifunction_by_pointer( c_pointer, 1, NvecI_DB, i_clean )
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      IF(Rvec_clean)  CALL DB_set_function_by_pointer( c_pointer, 1, NvecR_DB, u_clean )
                      IF(Ivec_clean) CALL DB_set_ifunction_by_pointer( c_pointer, 1, NvecI_DB, i_clean )
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO
    
    IF ( BTEST(debug_level,3) ) &
         PRINT *,'DB is cleaned'
    
  END SUBROUTINE clean_DB

  !OLEG: 06/21/201 - this sets all IDs in the given list on the processors to 0 if no bits in positions pos_l:pos_h are present
  SUBROUTINE clean_id_by_list (list, pos_l, pos_h, proc_l, proc_h)
    USE precision
    USE wlt_vars
    USE debug_vars
    USE db_tree_vars        ! pointer
    USE parallel            ! par_size
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: list
    INTEGER, INTENT (IN) :: pos_l, pos_h
    INTEGER, INTENT(IN), OPTIONAL :: proc_l, proc_h ! for processors [proc_l, proc_h]
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1
    
    INTEGER :: ii,j, &
         id, wlt_type, face_type, proc, &
         proc_l_, proc_h_, num
    
    ! set processor limits
    proc_l_ = 0
    proc_h_ = par_size-1
    IF (PRESENT(proc_l).AND.PRESENT(proc_h)) THEN
       proc_l_ = proc_l
       proc_h_ = proc_h
    END IF

    num = 0
    DO proc = proc_l_, proc_h_
       DO j = 1, j_mx
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
                      
                      CALL DB_get_id_by_pointer ( c_pointer, id )
                      IF (IBITS(id,pos_l,pos_h-pos_l+1) == 0) THEN
                         id = 0
                         CALL DB_set_id_by_pointer ( c_pointer, id )
                      END IF
                      num = num + 1
                      
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO

    IF ( BTEST(debug_level,3) ) &
         PRINT *,'DB id is cleaned: num=', num
    
  END SUBROUTINE clean_id_by_list

  !OLEG: 03/16/2007 - modify, not to clean id for in/out point, once introduced, and flag idicates to do so
  !  make sure that there could be multiple objects
  SUBROUTINE clean_id_DB (list, proc_l, proc_h)
    USE precision
    USE wlt_vars
    USE debug_vars
    USE db_tree_vars        ! pointer
    USE parallel            ! par_size
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: list
    INTEGER, INTENT(IN), OPTIONAL :: proc_l, proc_h ! for processors [proc_l, proc_h]
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1
    
    INTEGER :: ii,j, &
         id, wlt_type, face_type, proc, &
         proc_l_, proc_h_, num
    
    ! set processor limits
    proc_l_ = 0
    proc_h_ = par_size-1
    IF (PRESENT(proc_l).AND.PRESENT(proc_h)) THEN
       proc_l_ = proc_l
       proc_h_ = proc_h
    END IF

    num = 0
    DO proc = proc_l_, proc_h_
       DO j = 1, j_mx
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list)
                IF(ii > 0) THEN
                   
                   DO WHILE (is_ok(c_pointer))
                      
                      CALL DB_get_id_by_pointer ( c_pointer, id )
                      IF (BTEST(id,pos_old)) THEN
                         id = IBSET(0,pos_old)
                      ELSE
                         id = 0
                      END IF
                      CALL DB_set_id_by_pointer ( c_pointer, id )
                      num = num + 1
                      
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, list)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                   
                END IF
             END DO
          END DO
       END DO
    END DO

    IF ( BTEST(debug_level,3) ) &
         PRINT *,'DB id is cleaned: num=', num
    
  END SUBROUTINE clean_id_DB

  SUBROUTINE COMPARE_DB (pos_high)
    USE precision
    USE wlt_vars
    USE sizes
    IMPLICIT NONE

    INTEGER, INTENT (IN) :: pos_high
!!$    INTEGER :: i, id, pos, i_num1, i_num2, j
!!$
!!$#ifdef TREE_NODE_POINTER_STYLE_C
!!$    INTEGER(pointer_pr) :: c_pointer                  ! pointer to node of tree structure (integer in C/C++)
!!$#elif defined TREE_NODE_POINTER_STYLE_F
!!$    TYPE(node), POINTER :: c_pointer                       ! (Fortran's native pointer)
!!$#endif
!!$
!!$
!!$
!!$  PRINT *, 'START COMPARE_DB'
!!$  PAUSE
!!$
!!$  i_num1 = 0
!!$  i_num2 = 0
!!$  i_p(1:dim) = SHAPE(i_c) - prd_DB
!!$  j = 1
!!$  DO WHILE ( mxyz_DB(1)*2**(j-1)  /= size(i_c,1) - 1 .AND. j < j_mx)
!!$     j = j + 1
!!$  END DO
!!$  DO i =1, dim
!!$     i_p(i) = i_p(i-1)*i_p(i)
!!$  END DO
!!$  PRINT *,'COMPARE_DB: j=',j
!!$  DO i = 1,i_p(dim)
!!$     ixyz_DB = INT(MOD(i-1,i_p(1:dim))/i_p(0:dim-1))
!!$     CALL DB_test_node(ixyz_DB,j,c_pointer)
!!$     IF(c_pointer == 0) THEN
!!$        id = 64
!!$     ELSE
!!$        CALL DB_get_id_by_pointer (c_pointer,id)
!!$     END IF
!!$     
!!$     IF( pos_high < pos_gho .AND. &
!!$         ((      i_c(ixyz_DB(1),ixyz_DB(2),jd*ixyz_DB(MIN(3,dim))) .AND. IBITS(id,pos_sig,pos_high-pos_sig+1) == 0 ) .OR. &
!!$          ( .NOT.i_c(ixyz_DB(1),ixyz_DB(2),jd*ixyz_DB(MIN(3,dim))) .AND. IBITS(id,pos_sig,pos_high-pos_sig+1) /= 0 )) ) THEN 
!!$        WRITE(*,'("ixyz=",3I4,$)') ixyz_DB*2**(j_mx-j)
!!$        WRITE(*,'(" i_c=",L1," id=",10I1)') i_c( ixyz_DB(1),ixyz_DB(2),jd*ixyz_DB(MIN(3,dim)) ), (IBITS(id,pos,1),pos=pos_sig,pos_gho-pos_sig+1)
!!$        IF(c_pointer /= 0) CALL DB_get_function_by_pointer(c_pointer,1,NvecR_DB,fvec(1:NvecR_DB))
!!$        WRITE(*,'("f=",20E12.5)') fvec
!!$        i_num1 = i_num1 +1
!!$     ELSE IF( pos_high == pos_gho .AND. &
!!$         ((      i_d(ixyz_DB(1),ixyz_DB(2),jd*ixyz_DB(MIN(3,dim))) .AND. IBITS(id,pos_sig,pos_high-pos_sig+1) == 0 ) .OR. &
!!$          ( .NOT.i_d(ixyz_DB(1),ixyz_DB(2),jd*ixyz_DB(MIN(3,dim))) .AND. IBITS(id,pos_sig,pos_high-pos_sig+1) /= 0 )) ) THEN 
!!$        WRITE(*,'("ixyz=",3I4,$)') ixyz_DB*2**(j_mx-j)
!!$        WRITE(*,'(" i_d=",L1," id=",10I1)') i_d( ixyz_DB(1),ixyz_DB(2),jd*ixyz_DB(MIN(3,dim)) ), (IBITS(id,pos,1),pos=pos_sig,pos_gho-pos_sig+1)
!!$        IF(c_pointer /= 0) CALL DB_get_function_by_pointer(c_pointer,1,NvecR_DB,fvec(1:NvecR_DB))
!!$        WRITE(*,'("f=",20E12.5)') fvec
!!$        i_num1 = i_num1 +1
!!$     ELSE
!!$        i_num2 = i_num2 +1
!!$     END IF
!!$  END DO
!!$  PRINT *, 'j=',j,' j_lev=',j_lev,' j_lev=',j_lev, ' j_mx=',j_mx
!!$  PRINT *, '# of wrong positions ',i_num1,' out of ',i_num1+i_num2
!!$  PAUSE

  END SUBROUTINE COMPARE_DB

  !need function MODVEC(X,Y) where X and Y are vectors of length n

  !*******************************************************************
  !*          SUBROUTINES for wavelet transform                      *
  !*******************************************************************

  SUBROUTINE wlt_trns_DB (ulocal, nlocal, ilow, ihigh, j_in, wlt_fmly, trnsf_type, flag) !, update_db_from_u)
    USE precision
    USE wlt_vars
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, ilow, ihigh, j_in, wlt_fmly, &
         trnsf_type, &       ! NORMAL/INTERNAL transform, internal does not include boundary points
         flag
    !    LOGICAL, INTENT (IN) :: update_db_from_u
    REAL (pr), DIMENSION (1:nlocal,1:ihigh-ilow+1), INTENT (INOUT) :: ulocal
    INTEGER  :: j
!!$    !!INTEGER :: step_in
!!$    INTEGER, DIMENSION(2*dim)::  ibch

!!$    IF (par_rank.EQ.0) PRINT *, 'lh_wlt=',lh_wlt; CALL parallel_finalize; STOP

!!$    ibch(1:2*dim) = 0
!!$    IF(trnsf_type == 1) ibch(1:2*dim) = ibc(1:2*dim)
!!$    !!step_in = 2**(j_mx - j_in)

    !    IF( update_db_from_u ) CALL  write_DB (ulocal(1:nlocal,1:ihigh-ilow+1), nlocal, ilow, ihigh, j_in)

    IF (flag > 0) THEN       ! forward transform
       DO j = j_in,2,-1
#if defined USE_WRK_LINES
          CALL wlt_trns_aux_DB_LINE (j, ilow, ihigh, wlt_fmly, trnsf_type, list_sig, flag)
          !CALL wlt_trns_aux_DB (j, ilow, ihigh, wlt_fmly, trnsf_type, list_sig, flag)
#else
          CALL wlt_trns_aux_DB (j, ilow, ihigh, wlt_fmly, trnsf_type, list_sig, flag)
#endif
       END DO
    ELSE IF (flag < 0) THEN  ! inverse transform
       DO j = 2,j_in
          !ERIC: error when calling working lines here with update
          CALL wlt_trns_aux_DB (j, ilow, ihigh, wlt_fmly, trnsf_type, list_sig, flag)
       END DO
    END IF

    ! read data from the database
    CALL  read_DB (ulocal(1:nlocal,1:ihigh-ilow+1), nlocal, ilow, ihigh, j_in)

  END SUBROUTINE wlt_trns_DB

  !LINES
  SUBROUTINE wlt_trns_aux_DB_LINE (j, ilow, ihigh, wlt_fmly, trnsf_type, list, flag)
    USE precision
    USE wlt_vars
    USE db_tree_vars        ! pointer
    USE parallel            ! par_size
    USE wlt_trns_vars       ! indx_wrk_lines
    USE debug_vars 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: j, ilow, ihigh, wlt_fmly, trnsf_type, list, flag
    REAL (pr), DIMENSION (ihigh-ilow+1) :: c_predict, dc_predict
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1
    
    INTEGER  :: ii, jj, ixpm, id, i_p_face(0:dim), face(dim)
    INTEGER  :: wlt_type, face_type, proc, proc_l_, proc_h_
    INTEGER :: idim
    INTEGER, DIMENSION(2*dim)::  ibch

    INTEGER, DIMENSION(dim) :: nxyz_j
    INTEGER :: n_buff
    INTEGER :: ext_proc, i_list, i_list_l, i_list_h, i_line, iloc
    INTEGER :: ixyzline_trns, ixyzline_stncl_j  !global ixyz component in direction of line 
    INTEGER :: i_h_loc, i_l_loc, itmp
    INTEGER :: j_df  !ERIC: possibly remove
    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: line_fcn 
    CALL timer_start(10)

    ! WORKING LINES: will need to test and verify:
    ! 1) parallel, serial, all values of n_update and n_predict and related parameters
    ! 2) wavelet filters
    ! 3) RESTART: all modes, both serial and parallel
    ! 4) j_tree_root > j_mn
    ! 5) check all transform types
    ! 6) algebraic BC types

    ! this is to be moved outside ------
    i_p_face(0) = 1
    DO idim=1,dim
       i_p_face(idim) = i_p_face(idim-1)*3
    END DO
    ! this is to be moved outside ------

    ibch(1:2*dim) = 0
    IF(trnsf_type == 1) ibch(1:2*dim) = ibc(1:2*dim)

    !low storage lists in lines (list_all implicit)
    IF(list==list_sig) THEN
       i_list_l = list_sig
       i_list_h = list_sig
    ELSE IF(list==list_gho) THEN
       i_list_l = list_gho
       i_list_h = list_gho
    ELSE IF(list==list_all) THEN
       i_list_l = list_sig
       i_list_h = list_gho
    ELSE
       PRINT *, 'ERROR: trns_lines - unknown list'
    END IF

    nxyz_j(1:dim) = mxyz_DB(1:dim)*2**(j-1) !- prd_DB(1:dim) + ONE(1:dim)   !ERIC: harmonize with nxyz_DB

    n_buff = MAX(n_prdct(wlt_fmly),n_updt(wlt_fmly))   !buffer zone for periodic lines
    !PRINT *, 'n_buff', n_buff
   ! PRINT *, 'nxyz_j', nxyz_j

    IF (flag > 0) THEN       ! forward transform
       ALLOCATE(line_fcn( -(2*n_buff-1)*MAXVAL(prd_DB(:)):MAXVAL(nxyz_j(:) - prd_DB(:) +(2*n_buff-1)*prd_DB(:)) ,1:ihigh-ilow+1) ) ! buffer matrix to explicitly account for periodicity
       DO idim = 1,dim ! transform along idim direction
          !ALLOCATE(line_fcn( -(2*n_buff-1)*prd_DB(idim):nxyz_j(idim) - prd_DB(idim) +(2*n_buff-1)*prd_DB(idim) ,1:ihigh-ilow+1) ) ! buffer matrix to explicitly account for periodicity

          !ALLOCATE(line_fcn( 0:nxyz_j(idim) - prd_DB(idim)  ,1:ihigh-ilow+1) ) !ERIC: check with Oleg to make sure there is no reason these buffer zones are mis-sized
          DO i_line = SUM(num_wrk_lines(0:idim-1)) + 1, SUM(num_wrk_lines(0:idim))  !go through all lines on that face 
             IF (ANY(n_updt(0:n_wlt_fmly).NE.0))  line_fcn = 0.0_pr  ! needed for update; compile-time flag?

             ! POPULATE LINE WITH FCN 
             DO ext_proc = 0,1 ! internal/external points
                DO i_list = i_list_l,i_list_h    !use list_all !ERIC: put safety check in setup that list_sig=1 and list_gho=2, esp whien working with list_util, [or are the only valid options list_sig and list_all?]
                   DO jj = 1, j     ! only up to j (level of transformation) level,  ERIC: don't need full population if we don't update, especially if we call by pointer later, it's redundant
                      DO ii = 1,indx_wrklines(jj,i_list,ext_proc,i_line)%length       !ERIC:index start from 0 or 1?
                         c_pointer     = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_NPTR) 
                         ixyzline_trns = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_IXYZLINE) 
                         CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, dc_predict )   !here pointer can be ZERO, reuse of variable dc_diff
                         line_fcn(ixyzline_trns/2**(j_mx-j),:) = dc_predict(:)    
                      END DO
                   END DO
                END DO
             END DO
             !PRINT *, 'line_fcn initial', line_fcn

             !explicitly account for periodicity
             line_fcn(- (2*n_buff-1)*prd_DB(idim):-1 ,:)  = line_fcn( nxyz_j(idim) - prd_DB(idim) + 1 -  (2*n_buff-1)*prd_DB(idim) : nxyz_j(idim) - prd_DB(idim)  ,:)
             line_fcn( nxyz_j(idim) - prd_DB(idim) +1 : nxyz_j(idim) - prd_DB(idim) + (2*n_buff-1)*prd_DB(idim),:) = line_fcn( 0 : -1 + (2*n_buff-1)*prd_DB(idim) ,:)


             !****** PREDICT STAGE ****** 
             jj = j                          ! for consistancy
             predict : DO ext_proc = 0,1  ! ERIC: or just interior points since update not used in parallel?
                DO i_list = i_list_l,i_list_h    !use list_all !ERIC: put safety check in setup that list_sig=1 and list_gho=2, esp whien working with list_util
                   DO ii = 1,indx_wrklines(jj,i_list,ext_proc,i_line)%length
                      ixyzline_trns = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_IXYZLINE)  !j_mx level,
                      c_pointer     = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_NPTR)      
                      IF(MOD(ixyzline_trns/2**(j_mx-j),2)==1) THEN  !only do odd points in the idim direction, ERIC: is there a way we can save this info for better access?
                         i_l_loc  = lh_wlt(low_limit,  predict_stage, wlt_fmly, trnsf_type, j, ixyzline_trns, idim)   
                         i_h_loc  = lh_wlt(high_limit, predict_stage, wlt_fmly, trnsf_type, j, ixyzline_trns, idim) 
                         c_predict(:)  = line_fcn(ixyzline_trns/2**(j_mx-j),:)
                         !CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, c_predict )    !ERIC: replace with direct queary from working line
                         DO ixpm = i_l_loc,i_h_loc
                            ixyzline_stncl_j = ixpm * 2 + ixyzline_trns/2**(j_mx-j) + 1  ! stencil, on the j level
                            !ixyzline_stncl_j = (1-prd_DB(idim))*ixyzline_stncl_j + prd_DB(idim)*MOD(ixyzline_stncl_j+9*(nxyz_j(idim) - prd_DB(idim) +1),nxyz_j(idim)-prd_DB(idim)+1) ! periodicity
                            c_predict(:) = c_predict(:) &
                                 - wgh_DB(ixpm,ixyzline_trns,j,wlt_fmly,trnsf_type,idim) * line_fcn(ixyzline_stncl_j,:)   
                         END DO
                         IF(i_l_loc ==0 .AND. i_h_loc ==0) PAUSE   !ERIC: diagnostic
                         
                         c_predict(:) = 0.5_pr*c_predict(:)
                         CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, c_predict )     !update database; done in final loop to minimize cache misses
                         line_fcn(ixyzline_trns/2**(j_mx-j),:) = c_predict(:)                     !update working line
                      END IF
                   END DO
                END DO
             END DO predict
             
             !#ifndef MULTIPROC
             IF (ANY(n_updt(0:n_wlt_fmly).NE.0)) THEN
                !explicitly account for periodicity : refresh buffer regions after predict
                line_fcn(- (2*n_buff-1)*prd_DB(idim):-1 ,:)  = line_fcn( nxyz_j(idim) - prd_DB(idim) + 1 -  (2*n_buff-1)*prd_DB(idim) : nxyz_j(idim) - prd_DB(idim)  ,:)
                line_fcn( nxyz_j(idim) - prd_DB(idim) +1 : nxyz_j(idim) - prd_DB(idim) + (2*n_buff-1)*prd_DB(idim),:) = line_fcn( 0 : -1 + (2*n_buff-1)*prd_DB(idim) ,:)
                
                !****** UPDATE STAGE ****** 
                update: DO jj = 1,j ! since some points might be at higher j_levels due do other dimensions
                   DO ext_proc = 0,1   !ERIC: not needed since update not used in parallel
                      DO i_list = i_list_l,i_list_h    !use list_all !ERIC: put safety check in setup that list_sig=1 and list_gho=2, esp whien working with list_util
                         DO ii = 1,indx_wrklines(jj,i_list,ext_proc,i_line)%length
                            ixyzline_trns = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_IXYZLINE)  !j_mx level,
                            c_pointer     = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_NPTR) 
                           IF( MOD(ixyzline_trns/2**(j_mx-j),2) ==0 & !only do even points in the idim direction, ERIC: is there a way we can save this info for better access?
                                 .AND. .NOT.((ixyzline_trns .EQ. 0 .AND. ibch(2*idim-1).EQ.1 ) &
                                 .OR. ( ixyzline_trns .EQ. nxyz_DB(idim)-prd_DB(idim) .AND. ibch(2*idim).EQ.1 )) ) THEN  !exclude faces
                               i_l_loc  = lh_wlt(low_limit,  update_stage, wlt_fmly, trnsf_type, j, ixyzline_trns, idim)   
                               i_h_loc  = lh_wlt(high_limit, update_stage, wlt_fmly, trnsf_type, j, ixyzline_trns, idim) 
                               !CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, c_predict )    !ERIC: replace with direct queary from working line
                               c_predict(:)  = line_fcn(ixyzline_trns/2**(j_mx-j),:)
!!$                               PRINT *, 'trns even  bfr', ixyz_DB/2**(j_mx-j_lev), c_predict
                               DO ixpm = i_l_loc,i_h_loc
                                  ixyzline_stncl_j = ixpm * 2 + ixyzline_trns/2**(j_mx-j) + 1  ! stencil, on the j level
                                  !ixyzline_stncl_j = (1-prd_DB(idim))*ixyzline_stncl_j + prd_DB(idim)*MOD(ixyzline_stncl_j+9*(nxyz_j(idim)-prd_DB(idim)+1),nxyz_j(idim)-prd_DB(idim)+1) ! periodicity, ERIC: go to buffered line for optimization?
                                  c_predict(:) = c_predict(:) &
                                       + wgh_DB(ixpm,ixyzline_trns,j,wlt_fmly,trnsf_type,idim) * line_fcn(ixyzline_stncl_j,:) 
                               END DO
                               CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, c_predict )
                               line_fcn(ixyzline_trns/2**(j_mx-j),:) = c_predict(:)                     !update working line 
                            END IF   !odd points
                         END DO    ! points on line
                      END DO    ! list
                   END DO   !proc
                END DO update
                
                !#endif
             END IF  ! if n_update .NE. 0
             !line_fcn = 0.0_pr
             
             !************* SET DATABASE  *************
!!$             itmp = 1
!!$             IF (ANY(n_updt(0:n_wlt_fmly).NE.0)) itmp = j    !only need j level if update not used
!!$             set_DB: DO jj = itmp,j ! since some points might be at higher j_levels due do other dimensions
!!$                DO ext_proc = 0,1   !ERIC: not needed since update not used in parallel
!!$                   DO i_list = i_list_l,i_list_h    !use list_all !ERIC: put safety check in setup that list_sig=1 and list_gho=2, esp whien working with list_util
!!$                      DO ii = 1,indx_wrklines(jj,i_list,ext_proc,i_line)%length
!!$                         ixyzline_trns = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_IXYZLINE)  !j_mx level,
!!$                         c_pointer     = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_NPTR) 
!!$                         IF( (MOD(ixyzline_trns/2**(j_mx-j),2) == 0 & !only do even points in the idim direction, ERIC: is there a way we can save this info for better access?
!!$                              .AND. .NOT.((ixyzline_trns .EQ. 0 .AND. ibch(2*idim-1).EQ.1 ) &                    ! end points
!!$                              .OR. ( ixyzline_trns .EQ. nxyz_DB(idim)-prd_DB(idim) .AND. ibch(2*idim).EQ.1 )) &
!!$                              .AND. (ANY(n_updt(0:n_wlt_fmly).NE.0)) )  &                                           ! if update required
!!$                              .OR. &
!!$                              (  MOD(ixyzline_trns/2**(j_mx-j),2) == 1) .AND. jj .EQ. j) THEN  
!!$                            CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, line_fcn(ixyzline_trns/2**(j_mx-j),:) )
!!$                         END IF   !odd points
!!$                      END DO    ! points on line
!!$                   END DO    ! list
!!$                END DO   !proc
!!$             END DO set_DB
             !************* END SET DATABASE ************

          END DO   ! all lines in that direction
          !DEALLOCATE(line_fcn)
       END DO    ! each direction
       DEALLOCATE(line_fcn)
    ELSE IF (flag < 0) THEN  ! inverse transform
       DO idim = dim,1,-1 ! transform along idim direction
          ALLOCATE(line_fcn( -(2*n_buff-1)*prd_DB(idim):nxyz_j(idim) - prd_DB(idim) +(2*n_buff-1)*prd_DB(idim) ,1:ihigh-ilow+1) ) ! buffer matrix to explicitly account for periodicity
          !ALLOCATE(line_fcn( 0:nxyz_j(idim) - prd_DB(idim)  ,1:ihigh-ilow+1) ) !ERIC: check with Oleg to make sure there is no reason these buffer zones are mis-sized
          !line_fcn = 0.0_pr
          DO i_line = SUM(num_wrk_lines(0:idim-1)) + 1, SUM(num_wrk_lines(0:idim))  !go through all lines on that face 
             IF (ANY(n_updt(0:n_wlt_fmly).NE.0))  line_fcn = 0.0_pr  ! needed for update at least in forward transform; skipping for parallel greatly increases speed

             ! POPULATE LINE WITH FCN 
             DO ext_proc = 0,1 ! internal/external points
                DO i_list = i_list_l,i_list_h    !use list_all !ERIC: put safety check in setup that list_sig=1 and list_gho=2, esp whien working with list_util, [or are the only valid options list_sig and list_all?]
                   DO jj = 1, j    ! only up to j (level of transformation) level
                      DO ii = 1,indx_wrklines(jj,i_list,ext_proc,i_line)%length       !ERIC:index start from 0 or 1?
                         c_pointer     = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_NPTR) 
                         ixyzline_trns = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_IXYZLINE) 
                         CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, dc_predict )   !here pointer can be ZERO, reuse of variable dc_diff
                         line_fcn(ixyzline_trns/2**(j_mx-j),:) = dc_predict(:)                                
                         !END IF
                      END DO
                   END DO
                END DO
             END DO
    !CALL timer_stop(11)


             !#ifndef MULTIPROC
             IF (ANY(n_updt(0:n_wlt_fmly).NE.0)) THEN
                !explicitly account for periodicity
                line_fcn(- (2*n_buff-1)*prd_DB(idim):-1 ,:)  = line_fcn( nxyz_j(idim) - prd_DB(idim) + 1 -  (2*n_buff-1)*prd_DB(idim) : nxyz_j(idim) - prd_DB(idim)  ,:)
                line_fcn( nxyz_j(idim) - prd_DB(idim) +1 : nxyz_j(idim) - prd_DB(idim) + (2*n_buff-1)*prd_DB(idim),:) = line_fcn( 0 : -1 + (2*n_buff-1)*prd_DB(idim) ,:)
                !****** UPDATE STAGE ****** 
                update_inv: DO jj = 1,j ! need to change to 1,j inneweer version
                   DO ext_proc = 0,1   !ERIC: not needed since update not used 
                      DO i_list = i_list_l,i_list_h    !use list_all !ERIC: put safety check in setup that list_sig=1 and list_gho=2, esp whien working with list_util
                         DO ii = 1,indx_wrklines(jj,i_list,ext_proc,i_line)%length
                            ixyzline_trns = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_IXYZLINE)  !j_mx level,
                            c_pointer     = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_NPTR)
                            IF(MOD(ixyzline_trns/2**(j_mx-j),2)==0 & !only do even points in the idim direction
                                 .AND. .NOT.((ixyzline_trns .EQ. 0 .AND. ibch(2*idim-1).EQ.1 ) &
                                 .OR. ( ixyzline_trns .EQ. nxyz_DB(idim)-prd_DB(idim) .AND. ibch(2*idim).EQ.1 )) ) THEN  !exclude faces

                                i_l_loc  = lh_wlt(low_limit,  update_stage, wlt_fmly, trnsf_type, j, ixyzline_trns, idim)   
                                i_h_loc  = lh_wlt(high_limit, update_stage, wlt_fmly, trnsf_type, j, ixyzline_trns, idim) 

                                !CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, c_predict )    !ERIC: replace with direct queary from working line
                                c_predict(:)  = line_fcn(ixyzline_trns/2**(j_mx-j),:)

                                  
                                !  i_l(idim) = lh_wlt(low_limit, update_stage,wlt_fmly,trnsf_type,j,ixyz_DB(idim),idim)
                                !  i_h(idim) = lh_wlt(high_limit,update_stage,wlt_fmly,trnsf_type,j,ixyz_DB(idim),idim)
                                DO ixpm = i_l_loc,i_h_loc
                                   ixyzline_stncl_j = ixpm * 2 + ixyzline_trns/2**(j_mx-j) + 1  ! stencil, on the j level
                                   !ixyzline_stncl_j = (1-prd_DB(idim))*ixyzline_stncl_j + prd_DB(idim)*MOD(ixyzline_stncl_j+9*(nxyz_j(idim)-prd_DB(idim)+1),nxyz_j(idim)-prd_DB(idim)+1) ! periodicity, ERIC: go to buffered line for optimization?                                     
                                     c_predict(:) = c_predict(:) &
                                          - wgh_DB(ixpm,ixyzline_trns,j,wlt_fmly,trnsf_type,idim) * line_fcn(ixyzline_stncl_j,:) 
                                  END DO
                                  CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, c_predict(:) )  !update database
                                  line_fcn(ixyzline_trns/2**(j_mx-j),:) = c_predict(:)                     !update working line
                               END IF
                            END DO
                         END DO
                      END DO
                   END DO update_inv                 
                 
              END IF
              
              !****** PREDICT STAGE ****** 
!!$          IF (list.NE.list_sig) PRINT *, 'predict_inv, jj=',j,'idim=',idim,'-----------------------'
              !explicitly account for periodicity : refresh buffer regions after update
              line_fcn(- (2*n_buff-1)*prd_DB(idim):-1 ,:)  = line_fcn( nxyz_j(idim) - prd_DB(idim) + 1 -  (2*n_buff-1)*prd_DB(idim) : nxyz_j(idim) - prd_DB(idim)  ,:)
              line_fcn( nxyz_j(idim) - prd_DB(idim) +1 : nxyz_j(idim) - prd_DB(idim) + (2*n_buff-1)*prd_DB(idim),:) = line_fcn( 0 : -1 + (2*n_buff-1)*prd_DB(idim) ,:)
              jj = j
              predict_inv: DO ext_proc = 0,1
                 DO i_list = i_list_l, i_list_h
                    DO ii = 1,indx_wrklines(jj,i_list,ext_proc,i_line)%length
                       ixyzline_trns = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_IXYZLINE)  !j_mx level,
                       c_pointer     = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_NPTR)     
                       IF( MOD(ixyzline_trns/2**(j_mx-j),2) == 1) THEN  !only do odd points in the idim direction
                          i_l_loc  = lh_wlt(low_limit,  predict_stage, wlt_fmly, trnsf_type, j, ixyzline_trns, idim)   
                          i_h_loc  = lh_wlt(high_limit, predict_stage, wlt_fmly, trnsf_type, j, ixyzline_trns, idim) 
                          !CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, c_predict )
                          !c_predict(:) = 2.0_pr*c_predict(:)
                          c_predict(:)  = 2.0_pr*line_fcn(ixyzline_trns/2**(j_mx-j),:)
                          DO ixpm = i_l_loc,i_h_loc
                             ixyzline_stncl_j = ixpm * 2 + ixyzline_trns/2**(j_mx-j) + 1  ! stencil, on the j level
                             !ixyzline_stncl_j = (1-prd_DB(idim))*ixyzline_stncl_j + prd_DB(idim)*MOD(ixyzline_stncl_j+9*(nxyz_j(idim)-prd_DB(idim)+1),nxyz_j(idim)-prd_DB(idim)+1) ! periodicity, ERIC: go to buffered line for optimization?
                             c_predict(:) = c_predict(:) &
                                  + wgh_DB(ixpm,ixyzline_trns,j,wlt_fmly,trnsf_type,idim) * line_fcn(ixyzline_stncl_j,:)  
                          END DO
                          line_fcn(ixyzline_trns/2**(j_mx-j),:) = c_predict(:)        !ERIC: necessary here?                        
                          CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, c_predict )
                          
                       END IF
                    END DO
                 END DO
              END DO predict_inv
              
              !*************SET DB*****************
!!$              itmp = 1
!!$             IF (ANY(n_updt(0:n_wlt_fmly).NE.0)) itmp = j    !only need j level if update not used
!!$              set_DB: DO jj = itmp,j ! need to change to 1,j inneweer version
!!$                 DO ext_proc = 0,1   !ERIC: not needed since update not used 
!!$                    DO i_list = i_list_l,i_list_h    !use list_all !ERIC: put safety check in setup that list_sig=1 and list_gho=2, esp whien working with list_util
!!$                       DO ii = 1,indx_wrklines(jj,i_list,ext_proc,i_line)%length
!!$                          ixyzline_trns = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_IXYZLINE)  !j_mx level,
!!$                          c_pointer     = indx_wrklines(jj,i_list,ext_proc,i_line)%p(ii,INDX_NPTR) 
!!$                          IF( (MOD(ixyzline_trns/2**(j_mx-j),2)==0 & !only do even points in the idim direction
!!$                               .AND. .NOT.((ixyzline_trns .EQ. 0 .AND. ibch(2*idim-1).EQ.1 ) &
!!$                               .OR. ( ixyzline_trns .EQ. nxyz_DB(idim)-prd_DB(idim) .AND. ibch(2*idim).EQ.1 )) &
!!$                               .AND. (ANY(n_updt(0:n_wlt_fmly).NE.0)) ) &
!!$                               .OR. &
!!$                                (MOD(ixyzline_trns/2**(j_mx-j),2) == 1  .AND. jj == j ) )THEN  !exclude faces
!!$                             CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, line_fcn(ixyzline_trns/2**(j_mx-j),:) )  !update database
!!$
!!$                          END IF
!!$                       END DO
!!$                    END DO
!!$                 END DO
!!$              END DO set_DB      
              !*****************************************

              !line_fcn = 0.0_pr      
           END DO
           DEALLOCATE(line_fcn)
        END DO
     END IF
     !IF (list.EQ.list_gho.AND.id.EQ.1) STOP
     
     CALL timer_stop(10)
  END SUBROUTINE wlt_trns_aux_DB_LINE

  !standard
  SUBROUTINE wlt_trns_aux_DB (j, ilow, ihigh, wlt_fmly, trnsf_type, list, flag, proc_l, proc_h)
    USE precision
    USE wlt_vars
    USE db_tree_vars        ! pointer
    USE parallel            ! par_size
    USE debug_vars 
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: j, ilow, ihigh, wlt_fmly, trnsf_type, list, flag
    INTEGER, INTENT(IN), OPTIONAL :: proc_l, proc_h
    REAL (pr), DIMENSION (ihigh-ilow+1) :: c_predict, dc_predict
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1
    
    INTEGER  :: ii, jj, ixpm, id, i_p_face(0:dim), face(dim)
    INTEGER  :: wlt_type, face_type, proc, proc_l_, proc_h_
    INTEGER :: idim, step_lev, step, step2
    INTEGER, DIMENSION(2*dim)::  ibch
    CALL timer_start(10)
    
    ! this is to be moved outside ------
    i_p_face(0) = 1
    DO idim=1,dim
       i_p_face(idim) = i_p_face(idim-1)*3
    END DO
    ! this is to be moved outside ------


    proc_l_ = 0; proc_h_ = par_size-1
    IF (PRESENT(proc_l)) THEN
       proc_l_ = proc_l
       proc_h_ = proc_h
    END IF
    

    ibch(1:2*dim) = 0
    IF(trnsf_type == 1) ibch(1:2*dim) = ibc(1:2*dim)


    step_lev = 2**(j_mx - j_lev)
    step  = 2**(j_mx-j)
    step2 = 2*step


    IF (flag > 0) THEN       ! forward transform
       DO idim = 1,dim ! transform along idim direction
          !****** PREDICT STAGE ****** 
          predict: DO jj = j,j
             DO wlt_type = 1,2**dim-1
                ixyz_wlt_DB(:) = IBITS(wlt_type,ivec(:)-1,1)
                IF (ixyz_wlt_DB(idim) == 1) THEN ! odd points in idim-direction
                   DO face_type = 0, 3**dim - 1
                      DO proc = proc_l_, proc_h_ !0, par_size-1
                         CALL DB_get_initial_type_level_node (proc, wlt_type, jj, face_type, ii, c_pointer, list)
                         !IF(ii > 0) THEN
                            
                            DO WHILE (is_ok(c_pointer))
                               
                               CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                               ixyz1_DB = ixyz_DB
                               CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, c_predict )
!!$                               PRINT *, 'trns odd  bfr', ixyz_DB/2**(j_mx-j_lev), c_predict
                               
                               i_l(idim) = lh_wlt(low_limit, predict_stage,wlt_fmly,trnsf_type,j,ixyz_DB(idim),idim)
                               i_h(idim) = lh_wlt(high_limit,predict_stage,wlt_fmly,trnsf_type,j,ixyz_DB(idim),idim)
                               
!!$                            IF (par_rank.EQ.0) PRINT *, '$$1',ixyz_DB, c_predict(1), i_l(idim), i_h(idim)
                               
                               DO ixpm = i_l(idim),i_h(idim)
                                  ixyz1_DB(idim) = ixpm * step2 + ixyz_DB(idim) + step
                                  ixyz1_DB(idim) = (1-prd_DB(idim))*ixyz1_DB(idim) + prd_DB(idim)*MOD(ixyz1_DB(idim)+9*nxyz_DB(idim),nxyz_DB(idim))
                                  
                                  CALL DB_get_function_by_jmax_coordinates(ixyz1_DB,ilow, ihigh, dc_predict) ! 0 if node not present
!!$                               IF (par_rank.EQ.0) PRINT *, '  $$1', ixyz1_DB, dc_predict(1)
!!$                                  PRINT *, '  GET ',ixyz1_DB/2**(j_mx-j_lev), dc_predict
                                  
                                  c_predict(:) = c_predict(:) &
                                       - wgh_DB(ixpm,ixyz_DB(idim),j,wlt_fmly,trnsf_type,idim) * dc_predict(:) 
                               END DO
                               c_predict(:) = 0.5_pr*c_predict(:)
                               CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, c_predict )
!!$                            IF (par_rank.EQ.0) PRINT *, '  $$1', 'set to',c_predict
!!$                               PRINT *, 'trns odd aftr', ixyz_DB/2**(j_mx-j_lev), c_predict
!!$                               PRINT *, ' '
#ifdef TREE_NODE_POINTER_STYLE_C
                               CALL DB_get_next_type_level_node (proc, wlt_type, jj, face_type, c_pointer, c_pointer1, list)
                               c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                               CALL DB_get_next_type_level_node (c_pointer)
#endif
                            END DO
                            
                         !END IF
                         END DO
                   END DO
                END IF
             END DO
          END DO predict

!#ifndef MULTIPROC
          IF (ANY(n_updt(0:n_wlt_fmly).NE.0)) THEN
          !****** UPDATE STAGE ****** 
          update: DO jj = 1,j ! need to change to 1,j inneweer version
             DO wlt_type = MIN(jj-1,1),2**dim-1
                ixyz_wlt_DB(:) = MAX(0,jj+1-j)*IBITS(wlt_type,ivec(:)-1,1) ! points on levels coarser thatn j are of 0 type
!!$                PRINT *, 'wlt_type/ixyz_wlt_DB=',wlt_type, ixyz_wlt_DB(:)

                IF (ixyz_wlt_DB(idim) == 0) THEN                           ! even points in idim-direction
                   DO face_type = 0, 3**dim - 1
                      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
!!$                      PRINT *, 'face_type=', face_type,'face=', face
                      
                      IF ( (face(idim).EQ.-1.AND.ibch(2*idim-1).EQ.1).OR. &     ! left algebraic bc, skips points
                           (face(idim).EQ.1.AND.ibch(2*idim).EQ.1) ) CYCLE      ! right ...

                      DO proc = proc_l_, proc_h_ !0, par_size-1
                         CALL DB_get_initial_type_level_node (proc, wlt_type, jj, face_type, ii, c_pointer, list)
                         !IF (ii > 0) THEN

                            DO WHILE (is_ok(c_pointer))

                               CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                               ixyz1_DB = ixyz_DB
                               CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, c_predict )
!!$                               PRINT *, 'trns even  bfr', ixyz_DB/2**(j_mx-j_lev), c_predict

                               i_l(idim) = lh_wlt(low_limit, update_stage,wlt_fmly,trnsf_type,j,ixyz_DB(idim),idim)
                               i_h(idim) = lh_wlt(high_limit,update_stage,wlt_fmly,trnsf_type,j,ixyz_DB(idim),idim)

!!$                            IF (par_rank.EQ.0) PRINT *,'   $2',ixyz_DB,c_predict(1), i_l(idim), i_h(idim)

                               DO ixpm = i_l(idim),i_h(idim)
                                  ixyz1_DB(idim) = ixpm * step2 + ixyz_DB(idim) + step
                                  ixyz1_DB(idim) = (1-prd_DB(idim))*ixyz1_DB(idim) + prd_DB(idim)*MOD(ixyz1_DB(idim)+9*nxyz_DB(idim),nxyz_DB(idim))

                                  CALL DB_get_function_by_jmax_coordinates(ixyz1_DB,ilow, ihigh, dc_predict ) ! 0 if node not present
!!$                               IF (par_rank.EQ.0) PRINT *,'     $2',ixyz1_DB,dc_predict(1)
!!$                                  PRINT *, '  GET ',ixyz1_DB/2**(j_mx-j_lev), dc_predict

                                  c_predict(:) = c_predict(:) &
                                       + wgh_DB(ixpm,ixyz_DB(idim),j,wlt_fmly,trnsf_type,idim) * dc_predict(:) 
                               END DO
                               CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, c_predict )
!!$                               IF (par_rank.EQ.0) PRINT *,'     $2', 'set to',c_predict(1)

#ifdef TREE_NODE_POINTER_STYLE_C
                               CALL DB_get_next_type_level_node (proc, wlt_type, jj, face_type, c_pointer, c_pointer1, list)
                               c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                               CALL DB_get_next_type_level_node (c_pointer)
#endif
!!$                               PRINT *, 'trns even aftr', ixyz_DB/2**(j_mx-j_lev), c_predict
!!$                               PRINT *, ' '
                            END DO

                         !END IF
                      END DO

                   END DO
                END IF
             END DO
          END DO update
!#endif
          END IF

       END DO
    ELSE IF (flag < 0) THEN  ! inverse transform
       DO idim = dim,1,-1 ! transform along idim direction

!#ifndef MULTIPROC
          IF (ANY(n_updt(0:n_wlt_fmly).NE.0)) THEN
          !****** UPDATE STAGE ****** 
          update_inv: DO jj = 1,j ! need to change to 1,j inneweer version
             DO wlt_type = MIN(jj-1,1),2**dim-1
                ixyz_wlt_DB(:) = MAX(0,jj+1-j)*IBITS(wlt_type,ivec(:)-1,1) ! points on levels coarser thatn j are of 0 type
                IF (ixyz_wlt_DB(idim) == 0) THEN                           ! even points in idim-direction
                   DO face_type = 0, 3**dim - 1
                      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
                      
                      IF ( (face(idim).EQ.-1.AND.ibch(2*idim-1).EQ.1).OR. &     ! left algebraic bc, skips points
                           (face(idim).EQ.1.AND.ibch(2*idim).EQ.1) ) CYCLE      ! right ...
                      
                      DO proc = proc_l_, proc_h_ !0, par_size-1
                         CALL DB_get_initial_type_level_node (proc, wlt_type, jj, face_type, ii, c_pointer, list)   
                         !IF (ii > 0) THEN

                            DO WHILE (is_ok(c_pointer))

                               CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                               ixyz1_DB = ixyz_DB
                               ! Find previous (i_l) and next (i_h) point in each direction
                               CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, c_predict )
!!$                            CALL DB_set_id_by_pointer (c_pointer, 123)!@@@

                               i_l(idim) = lh_wlt(low_limit, update_stage,wlt_fmly,trnsf_type,j,ixyz_DB(idim),idim)
                               i_h(idim) = lh_wlt(high_limit,update_stage,wlt_fmly,trnsf_type,j,ixyz_DB(idim),idim)
                               DO ixpm = i_l(idim),i_h(idim)
                                  ixyz1_DB(idim) = ixpm * step2 + ixyz_DB(idim) + step
                                  ! next line is the slowest
                                  ixyz1_DB(idim) = (1-prd_DB(idim))*ixyz1_DB(idim) + prd_DB(idim)*MOD(ixyz1_DB(idim)+9*nxyz_DB(idim),nxyz_DB(idim))
!!$
!!$                               CALL DB_test_node (ixyz1_DB,j_mx,c_pointer1) !@@@
!!$                               IF (is_ok(c_pointer)) THEN
!!$                                  CALL DB_get_id_by_pointer (c_pointer1,id)
!!$                                  IF (id.EQ.123) STOP 'id is 123'
!!$                               END IF !@@@
                                  CALL DB_get_function_by_jmax_coordinates(ixyz1_DB,ilow, ihigh, dc_predict) ! 0 if node not present

                                  c_predict(:) = c_predict(:) &
                                       - wgh_DB(ixpm,ixyz_DB(idim),j,wlt_fmly,trnsf_type,idim) * dc_predict(:) 
                               END DO
                               CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, c_predict )

#ifdef TREE_NODE_POINTER_STYLE_C
                               CALL DB_get_next_type_level_node (proc,wlt_type,jj,face_type,c_pointer,c_pointer1,list)
                               c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                               CALL DB_get_next_type_level_node (c_pointer)
#endif
                            END DO

                         !END IF
                      END DO
                   END DO
                END IF
             END DO
          END DO update_inv
!#endif
          END IF

          !****** PREDICT STAGE ****** 
!!$          IF (list.NE.list_sig) PRINT *, 'predict_inv, jj=',j,'idim=',idim,'-----------------------'
          predict_inv: DO jj = j,j
             DO wlt_type = 1,2**dim-1
                ixyz_wlt_DB(:) = IBITS(wlt_type,ivec(:)-1,1)
                IF (ixyz_wlt_DB(idim) == 1) THEN ! odd points in idim-direction
                   DO face_type = 0, 3**dim - 1
                      DO proc = proc_l_, proc_h_ !0, par_size-1
                         CALL DB_get_initial_type_level_node (proc, wlt_type, jj, face_type, ii, c_pointer, list)
                         !IF(ii > 0) THEN
                            
                            DO WHILE (is_ok(c_pointer))
                               
                               CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                               ixyz1_DB = ixyz_DB
                               CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, c_predict )
                               
                               c_predict(:) = 2.0_pr*c_predict(:)
                               i_l(idim) = lh_wlt(low_limit, predict_stage,wlt_fmly,trnsf_type,j,ixyz_DB(idim),idim)
                               i_h(idim) = lh_wlt(high_limit,predict_stage,wlt_fmly,trnsf_type,j,ixyz_DB(idim),idim)
                               
                               DO ixpm = i_l(idim),i_h(idim)
                                  ixyz1_DB(idim) = ixpm * step2 + ixyz_DB(idim) + step
                                  ! next line is the slowest
                                  ixyz1_DB(idim) = (1-prd_DB(idim))*ixyz1_DB(idim) + prd_DB(idim)*MOD(ixyz1_DB(idim)+9*nxyz_DB(idim),nxyz_DB(idim))
                                  
                                  CALL DB_get_function_by_jmax_coordinates(ixyz1_DB,ilow, ihigh, dc_predict) ! 0 if node not present
                                  
                                  c_predict(:) = c_predict(:) &
                                       + wgh_DB(ixpm,ixyz_DB(idim),j,wlt_fmly,trnsf_type,idim) * dc_predict(:) 
                               END DO
                               CALL DB_set_function_by_pointer( c_pointer, ilow, ihigh, c_predict )


#ifdef TREE_NODE_POINTER_STYLE_C
                               CALL DB_get_next_type_level_node (proc, wlt_type, jj, face_type, c_pointer, c_pointer1, list)
                               c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                               CALL DB_get_next_type_level_node (c_pointer)
#endif
                            END DO
                            
                         !END IF
                      END DO
                   END DO
                END IF
             END DO
          END DO predict_inv
       END DO
    END IF
    !IF (list.EQ.list_gho.AND.id.EQ.1) STOP

    CALL timer_stop(10)
  END SUBROUTINE wlt_trns_aux_DB


  SUBROUTINE test_DB_values( ilow, ihigh )
    USE precision
    USE wlt_vars
    USE db_tree_vars        ! pointer
    USE parallel            ! par_size
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: ilow, ihigh
    INTEGER :: j, wlt_fmly, trnsf_type, list, flag
    REAL (pr), DIMENSION (ihigh-ilow+1) :: c_predict, dc_predict
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER  :: ii, jj, ixpm
    INTEGER  :: wlt_type, face_type, proc
    INTEGER :: idim, step_lev, step, step2, inum
    INTEGER, DIMENSION(2*dim)::  ibch

    DO proc = 0, par_size-1
       DO jj = 1,j_lev
          DO wlt_type = MIN(jj-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                ixyz_wlt_DB(:) = IBITS(wlt_type,ivec(:)-1,1)
                CALL DB_get_initial_type_level_node (proc, wlt_type, jj, face_type, ii, c_pointer, list_sig)
                
                DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                   CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                   CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, c_predict )
                   CALL DB_test_node(ixyz_DB,j_mx,c_pointer1)
                   IF(dim == 2) WRITE(*,'(i2,i2,"ixyz=",2(i3,1x),"c_pointer=",i16,I16,e12.5)') ilow,ihigh,ixyz_DB,c_pointer,c_pointer1,c_predict
                   IF(dim ==3 ) WRITE(*,'(i2,i2,"ixyz=",3(i3,1x),"c_pointer=",i16,I16,e12.5)') ilow,ihigh,ixyz_DB,c_pointer,c_pointer1,c_predict
                   CALL DB_get_next_type_level_node (proc, wlt_type, jj, face_type, c_pointer, c_pointer1, list_sig)
                   c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                   CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                   CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, c_predict )
                   CALL DB_test_node(ixyz_DB,j_mx,c_pointer1)
                   IF(dim == 2) WRITE(*,'(i2,i2,"ixyz=",2(i3,1x),e12.5)') ilow,ihigh,ixyz_DB,c_predict
                   IF(dim ==3 ) WRITE(*,'(i2,i2,"ixyz=",3(i3,1x),e12.5)') ilow,ihigh,ixyz_DB,c_predict
                   CALL DB_get_next_type_level_node (c_pointer)
#endif
                END DO
                
             END DO
          END DO
       END DO
    END DO
  END SUBROUTINE test_DB_values

  SUBROUTINE wlt_diff_DB (u, du, d2u, j_in, nlocal, ilow, ihigh, meth, id, meth_vect)
    USE precision
    USE wlt_vars
    USE parallel
    USE db_tree_vars        ! pointer
    USE debug_vars 
    !USE pde                 ! n_var
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: j_in, nlocal,  ilow, ihigh, meth, id
    REAL (pr), DIMENSION (1:nlocal,1:ihigh-ilow+1), INTENT (IN) :: u
    REAL (pr), DIMENSION (1:ihigh-ilow+1,1:nlocal,1:dim), INTENT (INOUT) :: du,d2u
    INTEGER  :: i, j
    INTEGER :: trnsf_type, wlt_fmly
    INTEGER :: wlt_type, face_type, ii, id1
    REAL (pr), DIMENSION (ihigh-ilow+1) :: c_diff
    REAL (pr), DIMENSION (1:nlocal,1:ihigh-ilow+1) :: u_tmp
    LOGICAL :: var_mask(ihigh-ilow+1)
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL :: meth_vect

#ifdef MULTIPROC
    ! The nodes have been already added in init_DB or in adapt_grid
    ! all what we need is value synchronization in sig list
    ! to be able to make forward transform on sig nodes.
    ! The list of significant nodes marked as from other processors
    ! (whose values to be received from the others)
    ! and the list of the nodes whose values to be sent to others
    ! have been already created in make_lists_for_communications()
    var_mask  = .TRUE.
    CALL request_known_list (var_mask, ihigh-ilow+1, list_sig, j_in)
!!$    ! make list and request the required nodes
!!$    ! (provide the mask which variables are required)
!!$    CALL make_list_and_request (var_mask, ihigh-ilow+1, list_sig, j_in)
#endif

    
!!$    IF(INT(ID/10) /= 1 ) du = 0.0_pr
!!$    IF(MOD(ID,10) /= 1 ) d2u = 0.0_pr


    wlt_fmly = MOD(meth,2)  
    trnsf_type = 0


#if defined USE_WRK_LINES
    DO j = j_in,2,-1
       !PRINT *, 'j=',j, 'calling wlt_trns_aux_DB(), ilow/ihigh=', ilow, ihigh
       !PRINT *, 'MIN/MAXVAL(ABS(u))=', MINVAL(ABS(u)), MAXVAL(ABS(u))
       !u_tmp = 0.0_pr
       CALL wlt_trns_aux_DB_LINE (j, ilow, ihigh, wlt_fmly, trnsf_type, list_sig, 1)
       !CALL wlt_trns_aux_DB (j, ilow, ihigh, wlt_fmly, trnsf_type, list_sig, 1)
       !CALL read_DB (u_tmp, nlocal, ilow, ihigh, j_in)
       !PRINT *, 'MIN/MAXVAL(ABS(u))=', MINVAL(ABS(u_tmp)), MAXVAL(ABS(u_tmp))
    END DO

    DO j = 1,MIN(j_in,j_lev)
       IF( j >= 2  ) CALL wlt_trns_aux_DB_LINE (j, ilow, ihigh, wlt_fmly, trnsf_type, list_all, -1)   !ERIC: is this loop necessary for lines?
       !IF( j >= 2  ) CALL wlt_trns_aux_DB (j, ilow, ihigh, wlt_fmly, trnsf_type, list_all, -1)
       IF( PRESENT(meth_vect) ) THEN
          IF (ANY(n_updt(0:n_wlt_fmly).NE.0)) THEN   !do line derivative on each level
             IF(INT(ID/10) == 1 ) CALL wlt_diff_aux_line_DB (du , j, j_in, nlocal, ilow, ihigh, meth, 1, METH_VECT=meth_vect) ! 1-st order derivative
             IF(MOD(ID,10) == 1 ) CALL wlt_diff_aux_line_DB (d2u, j, j_in, nlocal, ilow, ihigh, meth, 2, METH_VECT=meth_vect) ! 2-nd order derivative
          END IF
       ELSE
          !lines
          IF (ANY(n_updt(0:n_wlt_fmly).NE.0)) THEN
             IF(INT(ID/10) == 1 ) CALL wlt_diff_aux_line_DB (du , j, j_in, nlocal, ilow, ihigh, meth, 1) ! 1-st order derivative
             IF(MOD(ID,10) == 1 ) CALL wlt_diff_aux_line_DB (d2u, j, j_in, nlocal, ilow, ihigh, meth, 2) ! 2-nd order derivative
          END IF
       END IF
    END DO     !j
    IF (ALL(n_updt(0:n_wlt_fmly).EQ.0)) THEN    !do line derivative after full transform (since there is no update, this is equivalent)
       j = MIN(j_in,j_lev)
       IF( PRESENT(meth_vect) ) THEN
          IF(INT(ID/10) == 1 ) CALL wlt_diff_aux_line_noupdate_DB (du , j, j_in, nlocal, ilow, ihigh, meth, 1) ! 1-st order derivative
          IF(MOD(ID,10) == 1 ) CALL wlt_diff_aux_line_noupdate_DB (d2u, j, j_in, nlocal, ilow, ihigh, meth, 2) ! 2-nd order derivative
       ELSE 
          IF(INT(ID/10) == 1 ) CALL wlt_diff_aux_line_noupdate_DB (du , j, j_in, nlocal, ilow, ihigh, meth, 1, METH_VECT=meth_vect) ! 1-st order derivative
          IF(MOD(ID,10) == 1 ) CALL wlt_diff_aux_line_noupdate_DB (d2u, j, j_in, nlocal, ilow, ihigh, meth, 2, METH_VECT=meth_vect) ! 2-nd order derivative
       END IF
    END IF
   !diagnostic
    !IF(.NOT.PRESENT(meth_vect)) THEN
!!$       IF(INT(ID/10) == 1 ) THEN
!!$          IF(.NOT.(MAXVAL(du-du_line)==0.0_pr .AND. MINVAL(du-du_line)==0.0_pr)) THEN
!!$             PRINT *, ''
!!$             PRINT *, 'j=',j
!!$             DO idim = 1,dim
!!$                PRINT *, 'MAXDIFF du',idim, MAXVAL(du(:,:,idim)-du_line(:,:,idim))
!!$                PRINT *, 'MINDIFF du',idim, MINVAL(du(:,:,idim)-du_line(:,:,idim))
!!$                PRINT *, 'MAX/MIN du',idim, MAXVAL(du(:,:,idim)), MINVAL(du(:,:,idim))
!!$                PRINT *, 'MAX/MIN du_line',idim, MAXVAL(du_line(:,:,idim)), MINVAL(du_line(:,:,idim))
!!$                PRINT *, 'COUNT DIFF du', COUNT(du-du_line .NE. 0.0_pr)
!!$             END DO
!!$             PAUSE
!!$          END IF
!!$       ELSE IF(MOD(ID,10) == 1 ) THEN
!!$          IF(.NOT.(MAXVAL(d2u-d2u_line)==0.0_pr .AND. MINVAL(d2u-d2u_line)==0.0_pr)) THEN
!!$             PRINT *, ''
!!$             PRINT *, 'j=',j
!!$             DO idim = 1,dim
!!$                PRINT *, 'MAXDIFF d2u',idim, MAXVAL(d2u(:,:,idim)-d2u_line(:,:,idim))
!!$                PRINT *, 'MINDIFF d2u',idim, MINVAL(d2u(:,:,idim)-d2u_line(:,:,idim))
!!$                PRINT *, 'MAX/MIN d2u',idim, MAXVAL(d2u(:,:,idim)), MINVAL(d2u(:,:,idim))
!!$                PRINT *, 'MAX/MIN d2u_line',idim, MAXVAL(d2u_line(:,:,idim)), MINVAL(d2u_line(:,:,idim))
!!$                PRINT *, 'COUNT DIFF d2u', COUNT(d2u-d2u_line .NE. 0.0_pr)
!!$                PRINT *, ''
!!$                !DO i2 = 1,SIZE(d2u(:,:,idim),DIM=2)
!!$                !   IF( SUM(ABS(d2u(:,i2,idim)-d2u_line(:,i2,idim))) .NE.0.0_pr) THEN
!!$                !      PRINT *, i2,x(i2,idim), d2u(:,i2,idim),d2u_line(:,i2,idim)
!!$                !   END IF
!!$                !END DO
!!$             END DO
!!$             PAUSE
!!$          END IF
!!$       END IF
    !END IF

    !du = du_line
    !d2u = d2u_line

#else
    !standard derivatives and transforms
    DO j = j_in,2,-1
       !PRINT *, 'j=',j, 'calling wlt_trns_aux_DB(), ilow/ihigh=', ilow, ihigh
       !PRINT *, 'MIN/MAXVAL(ABS(u))=', MINVAL(ABS(u)), MAXVAL(ABS(u))
       !u_tmp = 0.0_pr
       CALL wlt_trns_aux_DB (j, ilow, ihigh, wlt_fmly, trnsf_type, list_sig, 1)
       !CALL read_DB (u_tmp, nlocal, ilow, ihigh, j_in)
       !PRINT *, 'MIN/MAXVAL(ABS(u))=', MINVAL(ABS(u_tmp)), MAXVAL(ABS(u_tmp))
    END DO
    
    DO j = 1,MIN(j_in,j_lev)
       IF( j >= 2  ) CALL wlt_trns_aux_DB (j, ilow, ihigh, wlt_fmly, trnsf_type, list_all, -1)
       IF( PRESENT(meth_vect) ) THEN
          IF(INT(ID/10) == 1 ) CALL wlt_diff_aux_DB (du , j, j_in, nlocal, ilow, ihigh, meth, 1, METH_VECT=meth_vect) ! 1-st order derivative
          IF(MOD(ID,10) == 1 ) CALL wlt_diff_aux_DB (d2u, j, j_in, nlocal, ilow, ihigh, meth, 2, METH_VECT=meth_vect) ! 2-nd order derivative
       ELSE
          IF(INT(ID/10) == 1 ) CALL wlt_diff_aux_DB (du , j, j_in, nlocal, ilow, ihigh, meth, 1) ! 1-st order derivative
          IF(MOD(ID,10) == 1 ) CALL wlt_diff_aux_DB (d2u, j, j_in, nlocal, ilow, ihigh, meth, 2) ! 2-nd order derivative
       END IF
    END DO     !j
#endif

 

!!$    PRINT *, 'at the end of  wlt_diff_DB'
!!$    CALL count_DB( MAXLIST=list_gho, FILE=6, VERB=.TRUE.)
    
    CALL clean_DB(list_gho,.TRUE.,.FALSE.)
    
  END SUBROUTINE wlt_diff_DB

  SUBROUTINE wlt_diff_aux_line_DB (du, jj, j_in, nlocal, ilow, ihigh, meth, order, meth_vect)
    USE precision
    USE wlt_vars          ! dim
    USE wlt_trns_vars     ! indx_DB
    USE debug_vars          ! dim
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jj, j_in, nlocal,  ilow, ihigh, meth, order
    REAL (pr), DIMENSION (1:ihigh-ilow+1,1:nlocal,1:dim), INTENT (INOUT) :: du
    REAL (pr), DIMENSION (ihigh-ilow+1) :: dc_diff
    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: c_diff
    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: line_fcn 
    LOGICAL, ALLOCATABLE, DIMENSION(:) :: line_sprt
    DECLARE_NODE_POINTER :: c_pointer

    INTEGER  :: iloc, ii, ipm, imeth, i_line, i_list, ext_proc
    INTEGER  :: j, j_df, j_df_l, j_df_h, i_l_loc, i_h_loc
    INTEGER :: ixyzline_diff, ixyzline_stncl_jj
    INTEGER :: idim, isize
    INTEGER, DIMENSION(dim) :: nxyz_jj

    INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL :: meth_vect
    INTEGER :: meth_lim
    INTEGER, ALLOCATABLE, DIMENSION(:) :: meth_temp

    CALL timer_start(9)

    !ERIC - TESTS:
    ! 1) test meth_vect for both update and no update
    ! 2) combine noupdate with regular diff_aux_line


    !INTEGER, ALLOCATABLE, DIMENSION(:) :: meth_temp
!!$    PRINT *,'before du: ', jj, MINVAL(ABS(du)), MAXVAL(ABS(du))
    IF(ALLOCATED(c_diff)) DEALLOCATE(c_diff)
    IF(ALLOCATED(meth_temp)) DEALLOCATE(meth_temp)
    IF( PRESENT(meth_vect) ) THEN
       ALLOCATE(c_diff(ihigh-ilow+1,size(meth_vect)))
       ALLOCATE(meth_temp(size(meth_vect)))
       meth_temp = meth_vect
       meth_lim = size(meth_vect)
    ELSE
       ALLOCATE(c_diff(ihigh-ilow+1,1))
       ALLOCATE(meth_temp(1))
       meth_temp = meth
       meth_lim = 1
    END IF
   
    IF( jj < j_in) THEN
       j_df_l = jj
       j_df_h = jj
    ELSE
       j_df_l = jj
       j_df_h = j_lev
    END IF

    nxyz_jj(1:dim) = mxyz_DB(1:dim)*2**(jj-1) !- prd(1:dim) + 1 

    DO idim = 1,dim
       !ALLOCATE(line_fcn( 0:mxyz_DB(idim)*2**(jj-1)  - prd(idim),1:ihigh-ilow+1))     !standard working line
       ALLOCATE(line_fcn( -(n_diff+1)*prd(idim):nxyz_jj(idim) - prd(idim) +(n_diff+1)*prd(idim) ,1:ihigh-ilow+1) ) ! buffer matrix to explicitly account for periodicity
       !ALLOCATE(line_sprt( -(n_diff+1)*prd(idim):nxyz_jj(idim) - prd(idim) +(n_diff+1)*prd(idim) ) )     ! buffer matrix to explicitly account for periodicity
       !ALLOCATE(line_sprt( 0:mxyz_DB(idim)*2**(jj-1)  - prd(idim)))    
       DO i_line = SUM(num_wrk_lines(0:idim-1)) + 1, SUM(num_wrk_lines(0:idim))  !go through all lines on that face 
          
          !initialize for new line
          line_fcn = 0.0_pr
          line_sprt = .FALSE.    

          !LOCATE SUPPORT POINTS - internal, list_sig  !OPTIONAL - this minimizes DB calls
!          DO j = 1,jj                     ! level of inverse transform
!             DO j_df = j_df_l, j_df_h     ! levels to take derivatives at

!                !***************** vector approach ***************
!                isize = indx_wrk_lines(j,j_df,list_sig,0,i_line)%length 
!                i_tmp_vect(1:isize,1) = indx_wrk_lines(j,j_df,list_sig,0,i_line)%ixyz_line
!                
!                i_tmp_vect(1:isize,2)  = lh_diff(meth, order, low_limit,  jj, i_tmp_vect(1:isize,1), idim) !ERIC: which j_level is ixyz_diff and j_level 
!                i_tmp_vect(1:isize,3)  = lh_diff(meth, order, high_limit, jj, i_tmp_vect(1:isize,1), idim)
!
!                DO ipm = MINVAL(i_tmp_vect(1:isize,2)),MAXVAL(i_tmp_vect(1:isize,3))
!                   WHERE ((i_tmp_vect(1:isize,2) .GE. ipm) .AND. (i_tmp_vect(1:isize,3) .LE. ipm))
!                       i_tmp_vect(1:isize,4) =  (i_tmp_vect(1:isize,1)/2**(j_mx-jj)+ipm)*(1-prd(idim)) + MODULO(i_tmp_vect(1:isize,1)/2**(j_mx-jj)+ipm,mxyz_DB(idim)*2**(jj-1)  )*prd(idim)
!                       line_sprt(i_tmp_vect(1:isize,4)) = .TRUE.
!                   END WHERE
!                END DO
                !*********************************************

                !*************** loop approach **************** 
!                DO ii = 1,indx_wrk_lines(j,j_df,list_sig,0,i_line)%length  !go through points
!                   ixyzline_diff = indx_wrk_lines(j,j_df,list_sig,0,i_line)%ixyz_line(ii)  !j_mx level 
!                   !determine the stencil limits
!                   i_l_loc  = lh_diff(meth, order, low_limit,  jj, ixyzline_diff, idim) !ERIC: which j_level is ixyzline_diff and j_level 
!                   i_h_loc  = lh_diff(meth, order, high_limit, jj, ixyzline_diff, idim)
!                   DO ipm = i_l_loc,i_h_loc
!                      ixyzline_stncl_jj = (ixyzline_diff/2**(j_mx-jj)+ipm)*(1-prd(idim)) + MODULO(ixyzline_diff/2**(j_mx-jj)+ipm,mxyz_DB(idim)*2**(jj-1)  )*prd(idim)
!                      line_sprt(ixyzline_stncl_jj) = .TRUE.  !mark this point for get from DB
!                   END DO
!                END DO
                !*********************************************

!             END DO
!          END DO

          ! POPULATE LINE WITH FCN 
          DO ext_proc = 0,1  ! internal/external points
             DO i_list = list_sig,list_gho    !use list_all  !ERIC: put safety check in setup that list_sig=1 and list_gho=2, esp whien working with list_util
                DO j = 1, jj   ! only up to jj (highest transformed) level
                   DO ii = 1,indx_wrklines(j,i_list,ext_proc,i_line)%length      
                      !only check stencil
                      !                         IF(  line_sprt(indx_wrk_lines(j,j_df,i_list,ext_proc,i_line)%ixyz_line(ii)/2**(j_mx-jj))  ) THEN !pull point from database
                      c_pointer     = indx_wrklines(j,i_list,ext_proc,i_line)%p(ii,INDX_NPTR) 
                      ixyzline_diff = indx_wrklines(j,i_list,ext_proc,i_line)%p(ii,INDX_IXYZLINE)
                      CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, dc_diff )   !here pointer can be ZERO, reuse of variable dc_diff
                      line_fcn(ixyzline_diff/2**(j_mx-jj),:) = dc_diff(:)                                
                      !END IF
                   END DO
                END DO
             END DO
          END DO   !j levels
          
          !explicitly account for periodicity
          line_fcn(- (n_diff+1)*prd(idim):-1 ,:)  = line_fcn( nxyz_jj(idim) - prd(idim) + 1 -  (n_diff+1)*prd(idim) : nxyz_jj(idim) - prd(idim)  ,:)
          line_fcn( nxyz_jj(idim) - prd(idim) +1 : nxyz_jj(idim) - prd(idim) + (n_diff+1)*prd(idim),:) = line_fcn( 0 : -1 + (n_diff+1)*prd(idim) ,:)

          !TAKE DERIVATIVES
          DO j = 1,jj                 !take derivatives for points on all j_lev
             DO ii = 1,indx_wrklines(j,list_sig,0,i_line)%length     
                iloc          = indx_wrklines(j,list_sig,0,i_line)%p(ii,INDX_ILOC)
                ixyzline_diff = indx_wrklines(j,list_sig,0,i_line)%p(ii,INDX_IXYZLINE)  !j_mx level 
                j_df          = indx_wrklines(j,list_sig,0,i_line)%p(ii,INDX_JDF)
                IF(j_df .GE. j_df_l .AND. j_df .LE. j_df_h) THEN
                   !determine the stencil limits
                   i_l_loc  = lh_diff(meth_temp(1), order, low_limit,  jj, ixyzline_diff, idim) 
                   i_h_loc  = lh_diff(meth_temp(1), order, high_limit, jj, ixyzline_diff, idim)
                   DO imeth = 2,meth_lim
                      i_l_loc  = MIN(i_l_loc,lh_diff(meth_temp(imeth), order, low_limit,  jj, ixyzline_diff, idim))  !ERIC: does this interfere with other parts of the code?
                      i_h_loc  = MAX(i_h_loc,lh_diff(meth_temp(imeth), order, high_limit, jj, ixyzline_diff, idim))
                   END DO

                   c_diff = 0.0_pr
                   
                   DO ipm = i_l_loc,i_h_loc
                      ixyzline_stncl_jj = (ixyzline_diff/2**(j_mx-jj)+ipm)      !using buffered periodic matrix - allows negative stencils
                      !ixyzline_stncl_jj = (ixyzline_diff/2**(j_mx-jj)+ipm)*(1-prd(idim)) + MODULO(ixyzline_diff/2**(j_mx-jj)+ipm,mxyz_DB(idim)*2**(jj-1)  )*prd(idim) !periodicity in index
                      DO imeth = 1,meth_lim
                         c_diff(:,imeth) = c_diff(:,imeth) + wgh_df_DB(ipm,ixyzline_diff,jj,meth_temp(imeth),order,idim) * line_fcn(ixyzline_stncl_jj,:) !multiply times weight, outside the stencil, are weights zero?
                      END DO
                   END DO
                   DO imeth = 1,meth_lim
                      du(:,iloc+nlocal/meth_lim*(imeth-1),idim) = c_diff(:,imeth)
                   END DO

                END IF
             END DO
          END DO   !j_levels

       END DO ! lines
       DEALLOCATE(line_fcn)
       !DEALLOCATE(line_sprt)
    END DO

    CALL timer_stop(9)
  END SUBROUTINE wlt_diff_aux_line_DB


  SUBROUTINE wlt_diff_aux_line_noupdate_DB (du, jj, j_in, nlocal, ilow, ihigh, meth, order, meth_vect)
    USE precision
    USE wlt_vars          ! dim
    USE wlt_trns_vars     ! indx_DB
    USE debug_vars          ! dim
    USE parallel
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jj, j_in, nlocal,  ilow, ihigh, meth, order
    REAL (pr), DIMENSION (1:ihigh-ilow+1,1:nlocal,1:dim), INTENT (INOUT) :: du
    REAL (pr), DIMENSION (ihigh-ilow+1) :: dc_diff
    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: c_diff
    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: line_fcn 
    DECLARE_NODE_POINTER :: c_pointer   
 
    INTEGER  :: iloc, ii, ipm, imeth, i_line, i_list, ext_proc
    INTEGER  ::  j, j_df, j_df_l, j_df_h, i_l_loc, i_h_loc
    INTEGER :: ixyzline_diff, ixyzline_stncl_jj
    INTEGER :: idim, step, step_lev

    INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL :: meth_vect
    INTEGER :: meth_lim
    INTEGER, ALLOCATABLE, DIMENSION(:) :: meth_temp

    CALL timer_start(9)

    !ERIC: check for j_in<j_lev

    !INTEGER, ALLOCATABLE, DIMENSION(:) :: meth_temp
!!$    PRINT *,'before du: ', jj, MINVAL(ABS(du)), MAXVAL(ABS(du))
    IF(ALLOCATED(c_diff)) DEALLOCATE(c_diff)
    IF(ALLOCATED(meth_temp)) DEALLOCATE(meth_temp)
    IF( PRESENT(meth_vect) ) THEN
       ALLOCATE(c_diff(ihigh-ilow+1,size(meth_vect)))
       ALLOCATE(meth_temp(size(meth_vect)))
       meth_temp = meth_vect
       meth_lim = size(meth_vect)
    ELSE
       ALLOCATE(c_diff(ihigh-ilow+1,1))
       ALLOCATE(meth_temp(1))
       meth_temp = meth
       meth_lim = 1
    END IF

    IF( jj < j_in) THEN
       j_df_l = 1
       j_df_h = jj
    ELSE
       j_df_l = 1
       j_df_h = j_lev
    END IF

    ALLOCATE(line_fcn( 0:MAXVAL(mxyz_DB(:))*2**(jj-1)  - MINVAL(prd(:)),1:ihigh-ilow+1))  !ERIC: single allocation; incorrect derivatives when calculated here

    DO idim = 1,dim
       !these arrays start from 1 (accessed through ixyz)
       !ALLOCATE(line_fcn( 0:mxyz_DB(idim)*2**(jj-1)  - prd(idim),1:ihigh-ilow+1))  !ERIC: single allocation
       !ALLOCATE(line_fcn( 1:ihigh-ilow+1,0:mxyz_DB(idim)*2**(jj-1)  - prd(idim)))  ! order switching

       DO i_line = SUM(num_wrk_lines(0:idim-1)) + 1, SUM(num_wrk_lines(0:idim))  !go through all lines on that face 
         

          !initialize for new line
          !line_fcn = 0.0_pr

          ! POPULATE LINE WITH FCN 
          ! CALL timer_start(11)
          DO i_list = list_sig,list_gho    !use list_all  !ERIC: put safety check in setup that list_sig=1 and list_gho=2, esp whien working with list_util
             DO ext_proc = 0,1  ! internal/external points
                DO j = 1, jj   ! only up to jj (highest transformed) level
                   DO ii = 1,indx_wrklines(j,i_list,ext_proc,i_line)%length       !ERIC:index start from 0 or 1?
                      c_pointer      = indx_wrklines(j,i_list,ext_proc,i_line)%p(ii,INDX_NPTR) 
                      ixyzline_diff  = indx_wrklines(j,i_list,ext_proc,i_line)%p(ii,INDX_IXYZLINE)
!CALL timer_stop(11)
                      CALL DB_get_function_by_pointer( c_pointer, ilow, ihigh, dc_diff )   !here pointer can be ZERO, reuse of variable dc_diff
                      line_fcn(ixyzline_diff/2**(j_mx-jj),:) = dc_diff(:)                                
!CALL timer_start(11)
                      !line_fcn(:,ixyzline_diff/2**(j_mx-jj)) = dc_diff(:)                                
                   END DO
                END DO
             END DO
          END DO    !j levels
!CALL timer_stop(11)
          !CALL timer_stop(11)

          !take derivatives at internal, list_sig points
!CALL timer_start(11)
          DO j = 1,jj                 !take derivatives for points on all j_lev
             DO ii = 1,indx_wrklines(j,list_sig,0,i_line)%length      
                iloc          = indx_wrklines(j,list_sig,0,i_line)%p(ii,INDX_ILOC)
                ixyzline_diff = indx_wrklines(j,list_sig,0,i_line)%p(ii,INDX_IXYZLINE)  !j_mx level 
                j_df          = indx_wrklines(j,list_sig,0,i_line)%p(ii,INDX_JDF)
!CALL timer_stop(11)
                !determine the stencil limits
                i_l_loc  = lh_diff(meth_temp(1), order, low_limit,  MIN(jj,j_df), ixyzline_diff, idim) 
                i_h_loc  = lh_diff(meth_temp(1), order, high_limit, MIN(jj,j_df), ixyzline_diff, idim)
                DO imeth = 2,meth_lim
                   i_l_loc  = MIN(i_l_loc,lh_diff(meth_temp(imeth), order, low_limit,  MIN(jj,j_df), ixyzline_diff, idim)) 
                   i_h_loc  = MAX(i_h_loc,lh_diff(meth_temp(imeth), order, high_limit, MIN(jj,j_df), ixyzline_diff, idim))
                END DO
                c_diff = 0.0_pr
                DO ipm = i_l_loc,i_h_loc
                   ixyzline_stncl_jj = (ixyzline_diff/2**(j_mx-jj)+ipm*2**(jj-MIN(jj,j_df)) )*(1-prd(idim)) + MODULO(ixyzline_diff/2**(j_mx-jj)+ipm*2**(jj-MIN(jj,j_df)),mxyz_DB(idim)*2**(jj-1)  )*prd(idim)
                   DO imeth = 1,meth_lim
                      c_diff(:,imeth) = c_diff(:,imeth) + wgh_df_DB(ipm,ixyzline_diff,MIN(jj,j_df),meth,order,idim) * line_fcn(ixyzline_stncl_jj,:) !multiply times weight
                      !c_diff(:,imeth) = c_diff(:,imeth) + wgh_df_DB(ipm,ixyzline_diff,MIN(jj,j_df),meth,order,idim) * line_fcn(:,ixyzline_stncl_jj) !multiply times weight
                   END DO
                END DO
                DO imeth = 1,meth_lim
                   du(:,iloc+nlocal/meth_lim*(imeth-1),idim) = c_diff(:,imeth)
                END DO
!CALL timer_start(11)
             END DO
          END DO   !j_levels

       END DO ! lines
       !DEALLOCATE(line_fcn)
    END DO
    DEALLOCATE(line_fcn)

    CALL timer_stop(9)
  END SUBROUTINE wlt_diff_aux_line_noupdate_DB



  SUBROUTINE wlt_diff_aux_DB (du, jj, j_in, nlocal, ilow, ihigh, meth, order, meth_vect)
    USE precision
    USE wlt_vars          ! dim
    USE wlt_trns_vars     ! indx_DB
    USE parallel
    USE debug_vars
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: jj, j_in, nlocal,  ilow, ihigh, meth, order
    REAL (pr), DIMENSION (1:ihigh-ilow+1,1:nlocal,1:dim), INTENT (INOUT) :: du
    REAL (pr), DIMENSION (ihigh-ilow+1) :: dc_diff
    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: c_diff
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER  :: iloc, ii, ipm, imeth
    INTEGER  :: wlt_type, face_type, j, j_df, j_df_l, j_df_h
    INTEGER :: idim, step, step_lev, id, cproc

    INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL :: meth_vect
    INTEGER :: meth_lim
    INTEGER, ALLOCATABLE, DIMENSION(:) :: meth_temp
    CALL timer_start(9)
!!$    PRINT *,'before du: ', jj, MINVAL(ABS(du)), MAXVAL(ABS(du))
    IF(ALLOCATED(c_diff)) DEALLOCATE(c_diff)
    IF(ALLOCATED(meth_temp)) DEALLOCATE(meth_temp)
    IF( PRESENT(meth_vect) ) THEN
       ALLOCATE(c_diff(ihigh-ilow+1,size(meth_vect)))
       ALLOCATE(meth_temp(size(meth_vect)))
       meth_temp = meth_vect
       meth_lim = size(meth_vect)
    ELSE
       ALLOCATE(c_diff(ihigh-ilow+1,1))
       ALLOCATE(meth_temp(1))
       meth_temp = meth
       meth_lim = 1
    END IF
    
    step_lev  = 2**(j_mx-j_lev)
    step  = 2**(j_mx-jj)
    IF( jj < j_in) THEN
       j_df_l = jj
       j_df_h = jj
    ELSE
       j_df_l = jj
       j_df_h = j_lev
    END IF
    DO j = 1, jj
       DO wlt_type = MIN(j-1,1),2**dim-1
          DO face_type = 0, 3**dim - 1
             DO j_df = j_df_l, j_df_h
                DO ii = 1, indx_DB(j_df,wlt_type,face_type,j)%length  

#ifdef TREE_NODE_POINTER_STYLE_C
                   c_pointer = indx_DB(j_df,wlt_type,face_type,j)%p(ii)%nptr
#elif defined TREE_NODE_POINTER_STYLE_F
                   c_pointer => indx_DB(j_df,wlt_type,face_type,j)%p(ii)%nptr
#endif

                   iloc = indx_DB(j_df,wlt_type,face_type,j)%p(ii)%i + indx_DB(j_in,wlt_type,face_type,j)%shift
                   CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                   DO idim = 1,dim  
                      !determine the stencil limits
                      i_l(idim)  = lh_diff(meth_temp(1), order, low_limit,  jj, ixyz_DB(idim), idim)  !ERIC: does this interfere with other parts of the code?
                      i_h(idim)  = lh_diff(meth_temp(1), order, high_limit, jj, ixyz_DB(idim), idim)
                      DO imeth = 2,meth_lim
                         i_l(idim)  = MIN(i_l(idim),lh_diff(meth_temp(imeth), order, low_limit,  jj, ixyz_DB(idim), idim))  !ERIC: does this interfere with other parts of the code?
                         i_h(idim)  = MAX(i_h(idim),lh_diff(meth_temp(imeth), order, high_limit, jj, ixyz_DB(idim), idim))
                      END DO
                      c_diff = 0.0_pr
                      ixyz1_DB = ixyz_DB
                      DO ipm = i_l(idim),i_h(idim)
                         ixyz1_DB(idim) = (1-prd_DB(idim))*(ixyz_DB(idim)+ipm*step) &
                              + prd_DB(idim)*MOD(ixyz_DB(idim)+ipm*step+9*nxyz_DB(idim),nxyz_DB(idim))    
                         
!!$                         CALL DB_get_proc_by_coordinates( ixyz1_DB, j_mx, cproc )
!!$                         IF (cproc.NE.par_rank) THEN
!!$                            PRINT *, 'wlt_diff_aux_DB requested nonlocal node',ixyz1_DB, idim
!!$                         END IF
!!$                         CALL DB_test_node(ixyz1_DB,j_mx,c_pointer1)                           !here pointer can be ZERO
!!$                         CALL DB_get_function_by_pointer( c_pointer1, ilow, ihigh, dc_diff )   !here pointer can be ZERO
                         CALL DB_get_function_by_jmax_coordinates(ixyz1_DB,ilow, ihigh, dc_diff)  !retreive point
                         DO imeth = 1,meth_lim
                            c_diff(:,imeth) = c_diff(:,imeth) + wgh_df_DB(ipm,ixyz_DB(idim),jj,meth_temp(imeth),order,idim) * dc_diff(:) !multiply times weight, outside the stencil, are weights zero?
                         END DO
                            !IF(meth_lim>1)PRINT *, wgh_df_DB(ipm,ixyz_DB(idim),jj,meth_temp(1),order,idim),wgh_df_DB(ipm,ixyz_DB(idim),jj,meth_temp(2),order,idim) 
!!$                         PRINT *, 'dc_diff=', ixyz1_DB,ilow, ihigh, dc_diff !'wgh_df_DB=',wgh_df_DB(ipm,ixyz_DB(idim),jj,meth,order,idim)
                       END DO
                       DO imeth = 1,meth_lim
                          du(:,iloc+nlocal/meth_lim*(imeth-1),idim) = c_diff(:,imeth)
                       END DO
                   END DO
                END DO
             END DO
          END DO
       END DO
    END DO
    CALL timer_stop(9)
  END SUBROUTINE wlt_diff_aux_DB

  SUBROUTINE diff_diag_aux_DB ( du, nlocal, j_in, meth, meth1, order)
    USE precision
    USE wlt_vars          ! dim
    USE wlt_trns_vars     ! indx_DB
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: nlocal, j_in, meth, meth1, order
    REAL (pr), DIMENSION (1:nlocal,dim),   INTENT (INOUT) :: du
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    INTEGER  :: iD
    INTEGER  :: wlt_type, face_type, j, jj, j_df, j_df_l, j_df_h
    INTEGER :: idim, step, step_lev, ixyz(dim), ipm, ii, iloc
    INTEGER, PARAMETER :: first_order = 1

!!$    PRINT *, 'in =',du,'wgh_df_DB=',wgh_df_DB
    
    DO jj = 1,MIN(j_in,j_lev)
       step_lev  = 2**(j_mx-j_lev)
       step  = 2**(j_mx-jj)
       IF( jj < j_in) THEN
          j_df_l = jj
          j_df_h = jj
       ELSE
          j_df_l = jj
          j_df_h = j_lev
       END IF


       IF(order < 3) THEN


       DO j = 1, jj
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                DO j_df = j_df_l, j_df_h
                   DO ii = 1, indx_DB(j_df,wlt_type,face_type,j)%length  

#ifdef TREE_NODE_POINTER_STYLE_C
                      c_pointer = indx_DB(j_df,wlt_type,face_type,j)%p(ii)%nptr
#elif defined TREE_NODE_POINTER_STYLE_F
                      c_pointer => indx_DB(j_df,wlt_type,face_type,j)%p(ii)%nptr
#endif

                      iloc = indx_DB(j_df,wlt_type,face_type,j)%p(ii)%i + indx_DB(j_in,wlt_type,face_type,j)%shift
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                         DO idim = 1,dim
                            du(iloc,idim) = wgh_df_DB(0,ixyz_DB(idim),jj,meth,order,idim)
                            !PRINT *,' du()=',du(iloc,idim),ixyz_DB(idim),jj,meth,order,idim
                          END DO
                   END DO
                END DO
             END DO
          END DO
       END DO


       ELSE IF(order == 3) THEN        ! IF(order < 3) THEN


       DO j = 1, jj
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                DO j_df = j_df_l, j_df_h
                   DO ii = 1, indx_DB(j_df,wlt_type,face_type,j)%length  

#ifdef TREE_NODE_POINTER_STYLE_C
                      c_pointer = indx_DB(j_df,wlt_type,face_type,j)%p(ii)%nptr
#elif defined TREE_NODE_POINTER_STYLE_F
                      c_pointer => indx_DB(j_df,wlt_type,face_type,j)%p(ii)%nptr
#endif

                      iloc = indx_DB(j_df,wlt_type,face_type,j)%p(ii)%i + indx_DB(j_in,wlt_type,face_type,j)%shift
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
                         DO idim = 1,dim
                            i_l(idim)  = MAX(lh_diff(meth, first_order, low_limit,  jj, ixyz_DB(idim), idim), &
                                             -lh_diff(meth1, first_order, high_limit, jj, ixyz_DB(idim), idim) )
                            i_h(idim)  = MIN(lh_diff(meth, first_order, high_limit, jj, ixyz_DB(idim), idim), &
                                            -lh_diff(meth1, first_order, low_limit,  jj, ixyz_DB(idim), idim) )
                            du(iloc,idim) = 0.0_pr
                            DO ipm = i_l(idim),i_h(idim)
                               du(iloc,idim) = du(iloc,idim) + wgh_df_DB( ipm,ixyz_DB(idim),jj,meth, first_order,idim)* &
                                                               wgh_df_DB(-ipm,ixyz_DB(idim),jj,meth1,first_order,idim)
                            END DO
                         END DO
                   END DO
                END DO
             END DO
          END DO
       END DO


       END IF      ! IF(order < 3) THEN


    END DO

!!$    PRINT *,'out=',du

  END SUBROUTINE diff_diag_aux_DB


  PURE FUNCTION ixyz2j_DB (ixyz, Jmx) RESULT(j)
    USE precision
    USE wlt_vars
    IMPLICIT NONE 
    INTEGER, INTENT (IN):: Jmx
    INTEGER, DIMENSION(dim), INTENT (IN):: ixyz
    INTEGER :: i, j, k
    j = 1
    DO i = 1,dim
       k = 0
       DO WHILE (MOD(ixyz(i)+2**k, 2**(k+1)) /= 0 .AND. k < Jmx-1)
          k = k + 1
       END DO
       j = MAX(j,Jmx-k)
    END DO

  END FUNCTION ixyz2j_DB

  SUBROUTINE weights_DB (dA,nlocal,loc_list,pos_h)
    !--Calculates weights for volume integration based on the Trapezoid
    !--integration rule (second-order accurate).
    !--loc_list - list of points (significant, adjacent, ghost) used for calculation
    USE precision
    USE wlt_vars
    USE db_tree_vars        ! pointer
    USE parallel            ! par_size
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nlocal, loc_list, pos_h
    REAL(pr), DIMENSION(1:nlocal), INTENT(INOUT) :: dA
    INTEGER :: i, ii, j, jj, k, idim, case, case1
    INTEGER, DIMENSION(dim,0:1,0:2**dim-1) :: k_arr
    INTEGER, DIMENSION(dim,0:1) :: i_k
    REAL (pr), DIMENSION(dim) :: lxyz
    REAL (pr) :: shft(dim,0:1), dAh

    STOP 'in weights_DB'
!!$#ifdef TREE_NODE_POINTER_STYLE_C
!!$    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
!!$#elif defined TREE_NODE_POINTER_STYLE_F
!!$    TYPE(node), POINTER :: c_pointer, c_pointer1           ! (Fortran's native pointer)
!!$#endif
!!$
!!$    INTEGER :: wlt_type, face_type, proc
!!$    INTEGER :: step, id
!!$    LOGICAL :: check, check_cube
!!$
!!$    ! change to dim loops in accordance to DB plus use DB, not i_c
!!$
!!$    dA = 0.0_pr
!!$    i_k = 0
!!$    lxyz(:) = xyzlimits(2,:)-xyzlimits(1,:)
!!$
!!$    DO case = 0, 2**dim-1 
!!$       ixyz_DB(:) = IBITS(case,ivec(:)-1,1)
!!$       DO idim = 1,dim
!!$          DO k = 0,1
!!$             k_arr(idim,k,case)=((-1)**ixyz_DB(idim)-(-1)**k)/2
!!$          END DO
!!$       END DO
!!$    END DO
!!$
!!$    DO proc = 0, par_size-1
!!$       DO j = 1, j_lev
!!$          DO wlt_type = MIN(j-1,1),2**dim-1
!!$             DO face_type = 0, 3**dim - 1
!!$                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, loc_list)
!!$                IF(ii > 0) THEN
!!$                   
!!$                   DO WHILE (is_ok(c_pointer))
!!$#ifdef TREE_NODE_POINTER_STYLE_C
!!$                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
!!$                      CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) 
!!$#elif defined TREE_NODE_POINTER_STYLE_F
!!$                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz_DB )
!!$                      i = c_pointer%ival( nvarI_nwlt )
!!$#endif
!!$                      
!!$                      !go through all the nodes on the grid
!!$                      DO case = 0,2**dim-1
!!$                         loop_j: DO jj = j_lev, j, -1
!!$                            step = 2**(j_mx-jj)
!!$                            DO idim=1,dim !local cube of size step
!!$                               i_k(idim,:)=ixyz_DB(idim)+step*k_arr(idim,:,case)
!!$                            END DO
!!$                            shft = 0.0_pr
!!$                            check = .TRUE.
!!$                            DO idim = 1,dim
!!$                               IF(prd_DB(idim) == 1 .AND. i_k(idim,0) < 0) shft(idim,0)=lxyz(idim)
!!$                               IF(prd_DB(idim) == 1 .AND. i_k(idim,1) > nxyz_DB(idim)-prd_DB(idim)) shft(idim,1)=prd_DB(idim)*lxyz(idim)
!!$                               i_k(idim,:) = (1-prd_DB(idim))*i_k(idim,:)+prd_DB(idim)*MOD(i_k(idim,:)+9*nxyz_DB(idim),nxyz_DB(idim))
!!$                               check = (check .AND. (.NOT.( ANY(i_k(idim,:) > nxyz_DB(idim) - prd_DB(idim)) .OR. ANY(i_k(idim,:) < 0) ) ) )
!!$                            END DO
!!$                            IF(check) THEN
!!$                               check_cube = .TRUE.
!!$                               !checks if all vertices of the cube exists on the grid with node position types <= pos_h
!!$                               DO case1 = 0, 2**dim-1
!!$                                  ixyz_wlt_DB(:) = IBITS(case1,ivec(:)-1,1)
!!$                                  DO idim=1,dim !local cube of size step
!!$                                     ixyz1_DB(idim)=i_k(idim,ixyz_wlt_DB(idim))
!!$                                  END DO
!!$                                  CALL DB_test_node(ixyz1_DB(:),j_mx,c_pointer1)
!!$                                  
!!$#ifdef TREE_NODE_POINTER_STYLE_C
!!$                                  IF( c_pointer1 == 0 )  THEN                ! integer C/C++ pointer
!!$#elif defined TREE_NODE_POINTER_STYLE_F
!!$                                  IF( .NOT.ASSOCIATED(c_pointer1) ) THEN ! Fortran's native pointer
!!$#endif                      
!!$                                     check_cube = .FALSE.
!!$                                  ELSE
!!$                                     CALL DB_get_id_by_pointer ( c_pointer1, id )
!!$                                     IF(IBITS(id,pos_sig,pos_h-pos_sig+1) == 0 ) check_cube = .FALSE.
!!$                                  END IF
!!$                                  
!!$                               END DO
!!$                               IF(check_cube) THEN
!!$                                  dAh=1.0_pr
!!$                                  DO idim=1,dim
!!$                                     dAh=dAh*( xx_DB(i_k(idim,1),idim)-xx_DB(i_k(idim,0),idim)+shft(idim,0)+shft(idim,1) )
!!$                                  END DO
!!$                                  dA(i) = dA(i) + dAh/2.0_pr**dim
!!$                                  EXIT loop_j
!!$                               END IF
!!$                            END IF
!!$                         END DO loop_j
!!$                      END DO
!!$                      
!!$#ifdef TREE_NODE_POINTER_STYLE_C
!!$                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, loc_list)
!!$                      c_pointer = c_pointer1
!!$#elif defined TREE_NODE_POINTER_STYLE_F
!!$                      CALL DB_get_next_type_level_node (c_pointer)
!!$#endif
!!$                   END DO
!!$                   
!!$                END IF
!!$             END DO
!!$          END DO
!!$       END DO
!!$    END DO
!!$
!!$    PRINT *, 'WEIGHTS_DB: area=',SUM(dA)
!!$    !PAUSE

  END SUBROUTINE weights_DB

  SUBROUTINE check_active_nodes_DB
    USE precision
    USE util_vars
    USE share_consts
    USE wlt_vars            ! j_mx, dim
    USE db_tree_vars        ! pointer
    USE parallel            ! par_size
    IMPLICIT NONE
    INTEGER :: j, wlt_type, face_type, ii, id, ixyz(dim), proc
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1


    PRINT *, 'Checking active nodes'
    LOOP_J: DO proc = 0, par_size-1
       DO j = 1, j_mx
          DO wlt_type = MIN(j-1,1),2**dim - 1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, list_sig)
                IF(ii > 0) THEN
                   
#ifdef TREE_NODE_POINTER_STYLE_C
                   DO WHILE (is_ok(c_pointer))
                      CALL DB_get_id_by_pointer (c_pointer,id)
                      IF(.NOT.BTEST(id,pos_old)) THEN
                         CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                         PRINT *, id, ixyz(1:dim)
                      END IF
                      CALL DB_get_next_type_level_node (proc, wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                      c_pointer = c_pointer1
                   END DO
#elif defined TREE_NODE_POINTER_STYLE_F
                   DO WHILE (is_ok(c_pointer))
                      CALL DB_get_id_by_pointer (c_pointer,id)
                      IF(.NOT.BTEST(id,pos_old)) THEN
                         CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                         PRINT *, id, ixyz(1:dim)
                      END IF
                      CALL DB_get_next_type_level_node (c_pointer)
                   END DO
#endif
                   
                END IF
             END DO
          END DO
       END DO
    END DO LOOP_J

!!$  PAUSE

  END SUBROUTINE check_active_nodes_DB

  SUBROUTINE check_active_nodes_per_tree_DB(number_of_trees, tree_stats)
    USE precision
    USE util_vars
    USE share_consts
    USE wlt_vars            ! j_mx, dim
    USE db_tree_vars        ! pointer
    USE parallel            ! par_size
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: number_of_trees
    INTEGER, DIMENSION(0:dim,1:number_of_trees), INTENT(OUT) :: tree_stats
    INTEGER :: j, wlt_type, face_type, i, ii, it, id, ixyz(dim), txyz(dim), proc, i_pt(0:dim), t_max_coord(dim), step
    INTEGER :: tmp
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1

    step = 2**(j_mx-j_tree_root)
    tree_stats = 0

    i_pt(0) = 1                                                             ! 1D tree coordinate transform
    DO i=1,dim
       i_pt(i) = i_pt(i-1)*( mxyz(i)*2**(j_tree_root-1) + 1 - prd(i) )
       t_max_coord(i) =  mxyz(i)*2**(j_tree_root-1)
    END DO

    DO j = 1, j_lev
       DO wlt_type = MIN(j-1,1),2**dim - 1
          DO face_type = 0, 3**dim - 1
             CALL DB_get_initial_type_level_node (par_rank, wlt_type, j, face_type, ii, c_pointer, list_sig)
             !CALL DB_get_initial_type_level_node (par_rank, wlt_type, j, face_type, ii, c_pointer, list_all)
             IF(ii > 0) THEN           
                DO WHILE (is_ok(c_pointer))
                   CALL DB_get_id_by_pointer (c_pointer,id)
                   !IF(.NOT.BTEST(id,pos_old)) THEN
                   IF(.TRUE.) THEN
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                      txyz = INT(ixyz/step)
                      it = 1+SUM(txyz(1:dim)*i_pt(0:dim-1))
                      tree_stats(0,it) = tree_stats(0,it) +1 
                      DO i = 1,dim
                         tree_stats(i,it) = tree_stats(i,it) + 1 - MIN(1,MOD(ixyz(i),step))
                      END DO
                   END IF
                   CALL DB_get_next_type_level_node (par_rank, wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                   !CALL DB_get_next_type_level_node (par_rank, wlt_type,j,face_type,c_pointer,c_pointer1,list_all)
                   c_pointer = c_pointer1
                END DO
             END IF
          END DO
       END DO
    END DO
   
    CALL parallel_vector_sum(INTEGER=tree_stats, LENGTH=(dim+1)*number_of_trees)

  END SUBROUTINE check_active_nodes_per_tree_DB

  SUBROUTINE add_nodes_DB (j_out)
    USE precision
    USE additional_nodes
    USE db_tree_vars        ! pointer
    USE parallel            ! par_rank
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: j_out
    DECLARE_NODE_POINTER :: c_pointer

    INTEGER  :: ierr, i, cproc

    IF(additional_nodes_active) THEN 
       CALL add_additional_nodes ( j_out )
       !---------- include all points specified by user ------------------
       IF( n_additional_nodes > 0 .AND. ALLOCATED(ixyz_additional_nodes) ) THEN
          DO i = 1, n_additional_nodes
             CALL DB_get_proc_by_coordinates( ixyz_additional_nodes(1:dim,i), j_out, cproc )
             IF (cproc.EQ.par_rank) &
                  CALL DB_add_node( ixyz_additional_nodes(1:dim,i), j_out, ierr, c_pointer, idp(pos_adj), beg_list )
          END DO
       END IF
    END IF
    
  END SUBROUTINE add_nodes_DB

  
  !---------------------------------------------------------------------------------------------
  ! test if node pointer is valid
  FUNCTION is_ok( c_pointer )
    USE db_tree_vars        ! pointer
    IMPLICIT NONE
    LOGICAL :: is_ok
    DECLARE_NODE_POINTER :: c_pointer
    
#ifdef TREE_NODE_POINTER_STYLE_C
    is_ok = (c_pointer /= 0)
#elif defined TREE_NODE_POINTER_STYLE_F
    is_ok = (ASSOCIATED(c_pointer))
#endif

  END FUNCTION is_ok



  !---------------------------------------------------------------------------------------------
  ! set list of the nodes marked as from other processors
  ! whose values to be received from the others and
  ! set list of the nodes whose values to be sent to others
  ! (local sig + local gho which sig on other proc)
  RECURSIVE SUBROUTINE make_lists_for_communications( do_ghosts, n_var_comm )
    USE parallel                       ! procbuffer, etc.
    USE wlt_vars                       ! j_mx
    USE db_tree_vars                   ! pointer
    LOGICAL, INTENT(IN) :: do_ghosts   ! true - recursion is allowed (true for calls from adapt_grid, init_db)
    INTEGER, INTENT(IN) :: n_var_comm  ! maximum number of variables to transmit
    
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1, c_pointer2
    INTEGER :: proc, j, wlt_type, face_type, ii, &
         num, num_gs, ixyz(dim),  &  
         kk, size_node_to_recv, size_node_to_recv_gho, list, &
         num_gho, num_gho_which_are_sig, i
         
    INTEGER*8            :: i_p(0:dim) 

    
#ifdef MULTIPROC
    
    IF (.NOT.ALLOCATED(procbuffer_to_recv) ) THEN
       ALLOCATE (procbuffer_to_recv(j_mx,0:par_size-1))
       ALLOCATE (procbuffer_to_send(j_mx,0:par_size-1))
       ALLOCATE (procbuffer_to_recv_gho(j_mx,0:par_size-1))
       ALLOCATE (procbuffer_to_send_gho(j_mx,0:par_size-1))
    END IF
    procbuffer_to_recv = 0
    procbuffer_to_send = 0
    procbuffer_to_recv_gho = 0
    procbuffer_to_send_gho = 0

    
    ! set maximum numbers of nodes to request from other processors for all levels (both sig and gho)
    DO proc = 0, par_size-1
       IF (proc.NE.par_rank) THEN
          DO j = 1, j_mx
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                   procbuffer_to_recv(j,proc) = procbuffer_to_recv(j,proc) + ii
                END DO
             END DO
          END DO
       END IF
    END DO
    IF (do_ghosts) THEN
       DO proc = 0, par_size-1
          IF (proc.NE.par_rank) THEN
             DO j = 1, j_mx
                DO wlt_type = MIN(j-1,1),2**dim - 1
                   DO face_type = 0, 3**dim - 1
                      CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_gho)
                      procbuffer_to_recv_gho(j,proc) = procbuffer_to_recv_gho(j,proc) + ii
                   END DO
                END DO
             END DO
          END IF
       END DO
    END IF
    
    
    ! allocate space for the nodes to request from other processors
    ! (nodebuffer/valuebuffer have to be able to include ghosts which are sig on other proc
    ! and therefore to be added locally as sig)
    size_node_to_recv     = SUM( procbuffer_to_recv    (1:j_mx,0:par_size-1) )
    size_node_to_recv_gho = SUM( procbuffer_to_recv_gho(1:j_mx,0:par_size-1) )


    !WARNING: test
    IF(ALLOCATED(nodebuffer_to_recv)) DEALLOCATE (nodebuffer_to_recv)
    IF(ALLOCATED(valuebuffer_to_recv)) DEALLOCATE (valuebuffer_to_recv)
    IF(ALLOCATED(nodebuffer_to_recv_gho)) DEALLOCATE (nodebuffer_to_recv_gho)
    IF(ALLOCATED(boolbuffer_to_recv_gho)) DEALLOCATE (boolbuffer_to_recv_gho)



    IF ( ALLOCATED(nodebuffer_to_recv) .AND. SIZE(nodebuffer_to_recv).LT.size_node_to_recv+size_node_to_recv_gho ) THEN
       DEALLOCATE( nodebuffer_to_recv )
       DEALLOCATE( valuebuffer_to_recv )
    END IF
    IF ( .NOT.ALLOCATED(nodebuffer_to_recv) ) THEN
       ALLOCATE( nodebuffer_to_recv(size_node_to_recv+size_node_to_recv_gho) )
       ALLOCATE( valuebuffer_to_recv((size_node_to_recv+size_node_to_recv_gho)*n_var_comm) )
    END IF
    nodebuffer_to_recv = 0
    valuebuffer_to_recv = 0.0_pr

    IF ( ALLOCATED(nodebuffer_to_recv_gho) .AND. SIZE(nodebuffer_to_recv_gho).LT.size_node_to_recv_gho ) THEN
       DEALLOCATE( nodebuffer_to_recv_gho )
       DEALLOCATE( boolbuffer_to_recv_gho )
    END IF
    IF ( .NOT.ALLOCATED(nodebuffer_to_recv_gho) ) THEN
       ALLOCATE( nodebuffer_to_recv_gho(size_node_to_recv_gho) )
       ALLOCATE( boolbuffer_to_recv_gho(size_node_to_recv_gho) )
    END IF
    nodebuffer_to_recv_gho = 0
    boolbuffer_to_recv_gho = .FALSE.


    ! write 1D global index for the nodes to request from other processors
    i_p(0) = 1
    DO j=1,dim
       i_p(j) = i_p(j-1)*(mxyz(j)*2**(j_mx-1) + 1)
    END DO
    list = list_sig
    num = 0
    DO proc = 0, par_size-1
       IF (proc.NE.par_rank) THEN
          DO j = 1, j_mx
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list)
                   IF(ii > 0) THEN
                      DO WHILE (is_ok(c_pointer))

                         CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                         num = num + 1
                         nodebuffer_to_recv(num) = 1+SUM(ixyz(1:dim)*i_p(0:dim-1))
!!$                         PRINT *, 'sig node to recv',nodebuffer_to_recv(num),ixyz(1:dim)

#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                         c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                         CALL DB_get_next_type_level_node (c_pointer)
#endif                    
                      END DO
                   END IF
                END DO
             END DO
          END DO
       END IF
    END DO
    IF (do_ghosts) THEN
       list = list_gho
       num = 0
       DO proc = 0, par_size-1
          IF (proc.NE.par_rank) THEN
             DO j = 1, j_mx
                DO wlt_type = MIN(j-1,1),2**dim - 1
                   DO face_type = 0, 3**dim - 1
                      CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list)
                      IF(ii > 0) THEN
                         DO WHILE (is_ok(c_pointer))

                            CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                            num = num + 1
                            nodebuffer_to_recv_gho(num) = 1+SUM(ixyz(1:dim)*i_p(0:dim-1))
!!$                            PRINT *, 'gho node to recv',nodebuffer_to_recv_gho(num),ixyz(1:dim)

#ifdef TREE_NODE_POINTER_STYLE_C
                            CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                            c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                            CALL DB_get_next_type_level_node (c_pointer)
#endif                    
                         END DO
                      END IF
                   END DO
                END DO
             END DO
          END IF
       END DO
    END IF
    
    ! transfer 1D index for sig and gho nodes
    ! (nodebuffer/valuebuffer _to_send(_gho) as well
    ! as boolbuffer_to_send_gho are allocated inside;
    ! do_ghosts=.TRUE. during the first call only)
    CALL parallel_comm_mlfc (do_ghosts, n_var_comm)


    ! add ghosts which are sig on other processors to the local sig list
    ! (modify procbuffer_to_send/recv accordingly)
!!$    PRINT *, par_rank,'##comm_mlfc_gho (send): count/size', COUNT(boolbuffer_to_send_gho), SIZE(boolbuffer_to_send_gho)
!!$    PRINT *, par_rank,'##comm_mlfc_gho (recv): count/size', COUNT(boolbuffer_to_recv_gho), SIZE(boolbuffer_to_recv_gho)
!!$    PRINT *, par_rank,'do_ghosts=',do_ghosts,'COUNT(bool)=',COUNT(boolbuffer_to_recv_gho)

!!$    CALL count_DB( MAXLIST=list_gho, FILE=6, VERB=.TRUE.)
!!$    PAUSE 'after parallel_comm_mlfc'

!!$    num_gho_which_are_sig = COUNT(boolbuffer_to_recv_gho)
!!$    IF (.NOT.do_ghosts.OR.num_gho_which_are_sig.EQ.0) RETURN
    
    IF (.NOT.do_ghosts) THEN
       ! replace coordinates by c_pointers
       i_p(0) = 1
       DO i=1,dim
          i_p(i) = i_p(i-1)*(mxyz(i)*2**(j_mx-1) + 1)
       END DO
       
       ! set global n_transfer_send n_transfer_recv for _log file
       n_transfer_send = SUM( procbuffer_to_send(1:j_mx,0:par_size-1) )
       n_transfer_recv = SUM( procbuffer_to_recv(1:j_mx,0:par_size-1) )
       
       DO i=1,n_transfer_send
          ixyz(1:dim) = INT(MOD(nodebuffer_to_send(i)-1,i_p(1:dim))/i_p(0:dim-1))
          CALL DB_test_node( ixyz, j_mx, c_pointer )
          nodeptrbuffer_to_send(i) = c_pointer
       END DO
       ! it was the second call
       RETURN
    END IF
    
    
    IF (COUNT(boolbuffer_to_recv_gho).GT.0) THEN
       list = list_gho
       num = 0                      ! counter in ...buffer_to_recv_gho array
!!$       num_gs = 0                   ! number of newly added adj
       DO proc = 0, par_size-1
          IF (proc.NE.par_rank) THEN
             DO j = 1, j_mx
                DO wlt_type = MIN(j-1,1),2**dim - 1
                   DO face_type = 0, 3**dim - 1
                      CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list)
                      IF(ii > 0) THEN
                         DO WHILE (is_ok(c_pointer))

                            num = num + 1
                            c_pointer2 = c_pointer
#ifdef TREE_NODE_POINTER_STYLE_C
                            CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                            c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                            CALL DB_get_next_type_level_node (c_pointer)
#endif                    
                            IF (boolbuffer_to_recv_gho(num)) THEN
                               ! add that ghost as adj locally (since it is sig on some other proc)
                               CALL DB_set_id_by_pointer (c_pointer2, idp(pos_adj)+idp(pos_gho))
!!$                               CALL DB_get_coordinates_by_pointer (c_pointer2, ixyz)
!!$                               PRINT *, par_rank,'set id to',idp(pos_adj)+idp(pos_gho),'at',ixyz
!!$                               num_gs = num_gs + 1
                            END IF

                         END DO
                      END IF
                   END DO
                END DO
             END DO
          END IF
       END DO
    END IF
    
    !PRINT *, par_rank,'num_gs=',num_gs,'of',num
    !CALL count_DB( MAXLIST=list_gho, FILE=6, VERB=.TRUE.)
    ! rearrange sig list for communications
    ! (in future, this has to be done without communications)
    CALL make_lists_for_communications( .FALSE., n_var_comm )

#else
    ! global n_transfer_send n_transfer_recv for _log file
    n_transfer_send = 0
    n_transfer_recv = 0
#endif


  ! to visualize single processor boundary zone to be communicated
  ! PRINT nodes to be transferred for the given processor
!#define EBUG_SINGLE_PROC_ZONE
#ifdef EBUG_SINGLE_PROC_ZONE
    i_p(0) = 1
    DO i=1,dim
       i_p(i) = i_p(i-1)*(mxyz(i)*2**(j_mx-1) + 1)
    END DO
    n_transfer_send = SUM( procbuffer_to_send(1:j_mx,0:par_size-1) )
    
    OPEN (UNIT=123,FILE='nodes'//TRIM(par_rank_str)//'.dat',FORM='unformatted')
    WRITE (123) i_p(0:dim), &                          ! <--> 1D written index
         n_transfer_send                               ! n_transfer_send
    WRITE (123) nodebuffer_to_recv(1:n_transfer_send)  ! 1D index of the nodes
    
!!$    DO i=1,n_transfer_send
!!$       ixyz(1:dim) = INT(MOD(nodebuffer_to_recv(i)-1,i_p(1:dim))/i_p(0:dim-1))
!!$       WRITE (123, *) ixyz, nodebuffer_to_recv(i)
!!$    END DO
    CLOSE (123)
#endif


#ifdef INTEGER8_DEBUG_AR                                                                                                         
#ifdef MULTIPROC
    WRITE (*,'(A, I4, A, 4I12)') 'make_lists_for_communications  par_rank=', par_rank, ' i_p=', i_p
    WRITE (*,'(A, I4, A, I12)')  'make_lists_for_communications  par_rank=', par_rank, ' MAXVAL(nodebuffer_to_send(:))    =', MAXVAL(nodebuffer_to_send(:))
    WRITE (*,'(A, I4, A, I12)')  'make_lists_for_communications  par_rank=', par_rank, ' MAXVAL(nodebuffer_to_recv(:))    =', MAXVAL(nodebuffer_to_recv(:))
    WRITE (*,'(A, I4, A, I12)')  'make_lists_for_communications  par_rank=', par_rank, ' MAXVAL(nodebuffer_to_send_gho(:))=', MAXVAL(nodebuffer_to_send_gho(:))
    WRITE (*,'(A, I4, A, I12)')  'make_lists_for_communications  par_rank=', par_rank, ' MAXVAL(nodebuffer_to_recv_gho(:))=', MAXVAL(nodebuffer_to_recv_gho(:))
#endif
#endif

    
  END SUBROUTINE make_lists_for_communications



#ifdef MULTIPROC
  !---------------------------------------------------------------------------------------------
  ! request given variables from other processors
  SUBROUTINE request_known_list ( var, var_size, list, maxlev )
    USE parallel                       ! procbuffer(1:par_size)
    USE wlt_vars                       ! j_mx
    USE db_tree_vars                   ! pointer
    INTEGER, INTENT(IN) :: var_size, &                ! .LE.NvecR
         list, maxlev                                 ! use that list up to that level
    LOGICAL, INTENT(IN) :: var(1:var_size)            ! which variables to transfer,
    
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1, c_pointer2
    INTEGER :: proc, j, wlt_type, face_type, ii, num, &
         size_node, active_var, kk, &
         tpbr(0:par_size-1), startnum, id, anvar
    REAL(pr), POINTER :: valuebuffer_to_recv_ptr(:)
    
    
    ! numbers of nodes to request from other processors have been set in
    ! make_lists_for_communications as procbuffer_to_send/recv(lev,proc)
    ! and 1D index of that nodes have been stored in nodebuffer_to_send/recv(:)
    ! buffers for transfer values have been allocated as valuebuffer_to_send/recv(:)
    
    ! number of active variables
    anvar = COUNT( var(1:var_size) )

    ! transfer the data
    CALL parallel_comm_rkl ( var, var_size, maxlev )

    tpbr(0:par_size-1) = SUM( procbuffer_to_recv(1:j_mx,0:par_size-1), DIM=1 )*anvar !var_size
    valuebuffer_to_recv_ptr => valuebuffer_to_recv
    

    ! write the obtained values
    num = 0
    startnum = 1
    DO proc = 0, par_size-1
       IF (proc.NE.par_rank) THEN
          num = startnum
          
          DO j = 1, maxlev
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list)
                   IF(ii > 0) THEN
                      DO WHILE (is_ok(c_pointer))
                         
                         ! transfer real function values mode
!05.13.2011!  Not sure how to take  "DO kk=1,var_size  IF (var(kk)) THEN..."   out of loop
                         DO kk=1,var_size
                            IF (var(kk)) THEN
                               !PRINT *, 'writen obtained value', num, valuebuffer_to_recv(num)
                               CALL DB_set_function_by_pointer( c_pointer, kk, kk, valuebuffer_to_recv_ptr(num) )
                               num = num + 1
                            END IF
                         END DO
                         
#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                         c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                         CALL DB_get_next_type_level_node (c_pointer)
#endif
                            
                      END DO
                   END IF
                END DO
             END DO
          END DO
          
          startnum = startnum + tpbr(proc) !*var_size
       END IF
    END DO
    !WRITE (*, '("request_known_list at #",I3,":",I8)') par_rank, num

  END SUBROUTINE request_known_list
#endif

  
  !---------------------------------------------------------------------------------------------
  ! Send nodes of level>='j_mn_start' of list='list' of the boundary zone
  ! of the current processor to other processors.
  ! The other processors will add the nodes with ID<-->'pos_set' via DB_add_...
  !
  ! (this subroutine is empty for sequential code)
  SUBROUTINE make_list_and_inform (j_mn_start, list, pos_set)
    USE parallel                          ! procbuffer(1:par_size)
    USE wlt_vars                          ! j_mx
    USE db_tree_vars                   ! pointer
    INTEGER, INTENT(IN) :: j_mn_start, &  ! count nodes starting with that level
         list,                         &  ! use nodes from that list
         pos_set                          ! ID of newly added nodes (via DB_add_...)
#ifdef MULTIPROC
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1
    INTEGER :: proc, j, wlt_type, face_type, ii, &
         size_node, num, num_recv, &   
         ixyz(dim), i
    INTEGER*8              :: i_p(0:dim)   
    INTEGER*8, ALLOCATABLE :: nodebuffer(:)             ! store 1D node index 
    INTEGER*8, POINTER     :: nodebuffer_recv(:) 
    
    ! count the nodes to send to the other processors (j_mn_start-1 and lower levels has been added anyway)
    procbuffer(0:par_size-1) = 0
    DO proc = 0, par_size-1
       IF (proc.NE.par_rank) THEN
          DO j = j_mn_start, j_mx
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list)
                   IF(ii > 0) THEN
                      DO WHILE (is_ok(c_pointer))
                         procbuffer(proc) = procbuffer(proc) + 1
#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                         c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                         CALL DB_get_next_type_level_node (c_pointer)
#endif                    
                      END DO
                   END IF
                END DO
             END DO
          END DO
       END IF
    END DO
    ! allocate space and write 1D global index for nodes to send
    size_node = SUM( procbuffer(0:par_size-1) )
    ALLOCATE( nodebuffer(size_node) )
    i_p(0) = 1
    DO j=1,dim
       i_p(j) = i_p(j-1)*(mxyz(j)*2**(j_mx-1) + 1)
    END DO
    num = 0
    DO proc = 0, par_size-1
       IF (proc.NE.par_rank) THEN
          DO j = j_mn_start, j_mx
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list)
                   IF(ii > 0) THEN
                      DO WHILE (is_ok(c_pointer))
                         num = num + 1
                         CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                         nodebuffer(num) = 1+SUM(ixyz(1:dim)*i_p(0:dim-1))
!!$                         PRINT *, 'ixyz=',ixyz,'index=',nodebuffer(num)
!!$                         PRINT *, 'back=', INT(MOD(nodebuffer(num)-1,i_p(1:dim))/i_p(0:dim-1))
#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                         c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                         CALL DB_get_next_type_level_node (c_pointer)
#endif                    
                      END DO
                   END IF
                END DO
             END DO
          END DO
       END IF
    END DO
!!$    PRINT *, 'proc',par_rank,'size=',num,'procbuffer=',procbuffer
    ! transfer the data
    ! (nodebuffer_recv(:) will be allocated inside)
    CALL parallel_comm_adj (nodebuffer, procbuffer, num, nodebuffer_recv, num_recv)
    ! set ID for the obtained nodes
    DO i = 1, num_recv
       ixyz(1:dim) = INT(MOD(nodebuffer_recv(i)-1,i_p(1:dim))/i_p(0:dim-1))
!!$       PRINT *, 'make_list_and_inform: at', par_rank, ixyz(1:dim)
       CALL set_id( ixyz, j_mx, pos_set, beg_list )
    END DO
    ! clean the buffers
    IF (num_recv.NE.0) DEALLOCATE( nodebuffer_recv )
    DEALLOCATE( nodebuffer ) 
    
#endif    
  END SUBROUTINE make_list_and_inform
  
  
  !---------------------------------------------------------------------------------------------
  ! Request nodes of the boundary zone of the current processor
  ! up to level='maxlev' of the list='list' from the other processors.
  !
  ! IDMODE-not present:  request given variables, var(var_size), from other processors
  ! IDMODE-    present:  request IDs. Nodes will get _exact_ IDs
  !                      via DB_set_id_by_pointer, _NOT_ like in DB_add... or set_id
  !
  ! (this subroutine is empty for sequential code)
  SUBROUTINE make_list_and_request( var, var_size, list, maxlev, IDMODE, ACT, IGNORENONEXISTENT )
    USE parallel                       ! procbuffer(1:par_size)
    USE wlt_vars                       ! j_mx
    USE db_tree_vars                   ! pointer
    INTEGER, INTENT(IN) :: var_size, &                ! n_var
         list, maxlev                                 ! use that list up to that level
    
    LOGICAL, INTENT(IN) :: var(1:var_size)            ! which variables to transfer
    LOGICAL, OPTIONAL, INTENT(IN) :: IDMODE, ACT, &   ! transfer IDs instead of real function values
         IGNORENONEXISTENT                            ! don't delete nonexistent on other pr nodes from the curr pr
#ifdef MULTIPROC
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1, c_pointer2
    REAL(pr), ALLOCATABLE :: valuebuffer(:)           ! values to transfer
    INTEGER :: proc, j, wlt_type, face_type, ii, &
         num, ixyz(dim), &
         size_node, active_var, kk, &
         mode                                         ! transfer: 0-real, 1-ID
    INTEGER, PARAMETER :: ID_of_nonpresent_node = -1  ! mark non-present nodes with that ID in parallel_comm
    LOGICAL :: IGNORE_NEN                             ! don't delete nonexistent on other pr nodes from the curr pr


    INTEGER,   ALLOCATABLE :: ivaluebuffer(:)         ! integer values to transfer 
    INTEGER*8, ALLOCATABLE :: nodebuffer(:)           ! store 1D node index        
    INTEGER*8              :: i_p(0:dim)                                             
    INTEGER :: id
    ! NOTE::  ivaluebuffer(:)  is not (global 1D ID) but is Node->id which is of Type ID (an integer equal to: 0,1,2,4,8,16,32,64,128)


!#define COMMDEBUG__make_list_and_request 
#ifdef COMMDEBUG__make_list_and_request   
    INTEGER, PARAMETER :: DU = 555        
#endif                                    



    IF (PRESENT(ACT)) THEN
       !DEALLOCATE( nodebuffer, valuebuffer, ivaluebuffer )
       RETURN
    END IF

    mode = 0
    IF (PRESENT(IDMODE)) mode = 1

    IGNORE_NEN = .FALSE.
    IF (PRESENT(IGNORENONEXISTENT)) IGNORE_NEN = IGNORENONEXISTENT


#ifdef COMMDEBUG__make_list_and_request      
    OPEN (UNIT=DU,FILE='debug.parallel_make_list_and_request'//par_rank_str)   
    WRITE (DU,*) '--- debug'//TRIM(par_rank_str)//' ---'                       
#endif    
    
    ! set numbers of nodes to request from other processors
    procbuffer(0:par_size-1) = 0
    DO proc = 0, par_size-1
       IF (proc.NE.par_rank) THEN
          DO j = 1, maxlev
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list)
                   IF(ii > 0) THEN
                      DO WHILE (is_ok(c_pointer))
                         
                         procbuffer(proc) = procbuffer(proc) + 1

#ifdef TREE_NODE_POINTER_STYLE_C

!#ifdef INTEGER8_DEBUG_AR
!     WRITE (*,'(A, I4, A, I4, A, I4, A, I4, A, I4, A, I4, A, I4, A, I4)') &
!     'make_list_and_request  par_rank=',par_rank, ' proc=',proc , ' wlt_type=',wlt_type, ' j=',j, ' face_type=',face_type, ' c_pointer=',c_pointer, ' c_pointer1=',c_pointer1, ' list=',list
!#endif

#ifdef COMMDEBUG__make_list_and_request
    WRITE (DU,*) ' proc=',proc , ' wlt_type=',wlt_type, ' j=',j, ' face_type=',face_type, ' c_pointer=',c_pointer, ' c_pointer1=',c_pointer1, ' list=',list
#endif

                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                         c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                         CALL DB_get_next_type_level_node (c_pointer)
#endif                    
                      END DO
                   END IF
                END DO
             END DO
          END DO
       END IF
    END DO

 

    ! allocate space and write 1D global index for that nodes to request
    size_node = SUM( procbuffer(0:par_size-1) )
    active_var = COUNT( var(1:var_size) )
    ALLOCATE( nodebuffer(size_node) )
    IF (mode.EQ.0) THEN
       ! transfer real function values
       ALLOCATE( valuebuffer(active_var*size_node) )
       ALLOCATE( ivaluebuffer(1) )                     ! for compiler
    ELSE IF (mode.EQ.1) THEN
       ! transfer IDs
       ALLOCATE( ivaluebuffer(active_var*size_node) )
       ALLOCATE( valuebuffer(1) )                      ! for compiler
    END IF
    
    i_p(0) = 1
    DO j=1,dim
       i_p(j) = i_p(j-1)*(mxyz(j)*2**(j_mx-1) + 1)
    END DO

#ifdef INTEGER8_DEBUG_AR
    PRINT *, ' par_rank=', par_rank, ' size_node=', size_node, ' active_var=', active_var       
    WRITE (*,'(A, I4, A, 4I12)') '  par_rank=', par_rank, ' i_p=', i_p                          
#endif

    
    num = 0
    DO proc = 0, par_size-1
       IF (proc.NE.par_rank) THEN
          DO j = 1, maxlev
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list)
                   IF(ii > 0) THEN
                      DO WHILE (is_ok(c_pointer))

                         CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                         num = num + 1
                         nodebuffer(num) = 1+SUM(ixyz(1:dim)*i_p(0:dim-1))
!!$                         PRINT *,'@@ ixyz=', ixyz
#ifdef TREE_NODE_POINTER_STYLE_C
                         CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                         c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                         CALL DB_get_next_type_level_node (c_pointer)
#endif                    
                      END DO
                   END IF
                END DO
             END DO
          END DO
       END IF
    END DO


#ifdef INTEGER8_DEBUG_AR
    WRITE (*,'(A, I4, A, 3I5, A, 3I4, A, 3I5)') '  par_rank=', par_rank, ' ixyz=', ixyz, ' mxyz=', mxyz, ' nxyz=', nxyz  
    PRINT *, '1 par_rank=', par_rank, ' MAXVAL(nodebuffer(:))=', MAXVAL(nodebuffer(:))                                   
#endif
    

    
!!$    PRINT *, '@@  var_size=',var_size
!!$    PRINT *, '@@  num=',num,', size_node=',size_node, ', active_var=',active_var
    ! transfer the data
    CALL parallel_comm(nodebuffer, valuebuffer, ivaluebuffer, var, size_node, active_var, var_size, mode)
    

#ifdef INTEGER8_DEBUG_AR
    IF (mode.EQ.0) THEN !=================================================================
       WRITE (*,'(A, I4, A, I1, A, I12)') '2 par_rank=', par_rank, ' mode=', mode, ' MAXVAL(nodebuffer(:))  =', MAXVAL(nodebuffer(:))   
       WRITE (*,'(A, I4, A, I1, A, F)')   '2 par_rank=', par_rank, ' mode=', mode, ' MAXVAL(valuebuffer(:)) =', MAXVAL(valuebuffer(:))  
    ELSE IF (mode.EQ.1) THEN !============================================================
       WRITE (*,'(A, I4, A, I1, A, I12)') '2 par_rank=', par_rank, ' mode=', mode, ' MAXVAL(nodebuffer(:))  =', MAXVAL(nodebuffer(:))   
       WRITE (*,'(A, I4, A, I1, A, I12)') '2 par_rank=', par_rank, ' mode=', mode, ' MAXVAL(ivaluebuffer(:))=', MAXVAL(ivaluebuffer(:)) 
    END IF !==============================================================================
#endif






    ! write the obtained values
    num = 0
    IF (mode.EQ.0) THEN


    DO proc = 0, par_size-1
       IF (proc.NE.par_rank) THEN
          DO j = 1, maxlev
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list)
                   IF(ii > 0) THEN
                      DO WHILE (is_ok(c_pointer))
                         
                            ! transfer real function values mode
!05.13.2011!  Not sure how to take  "DO kk=1,var_size  IF (var(kk)) THEN..."   out of loop
                             DO kk=1,var_size
                                IF (var(kk)) THEN
                                  num = num + 1
                                  CALL DB_set_function_by_pointer( c_pointer, kk, kk, valuebuffer(num) )
                               END IF
                            END DO
#ifdef TREE_NODE_POINTER_STYLE_C
                            CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                            c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                            CALL DB_get_next_type_level_node (c_pointer)
#endif                    
                         
                      END DO
                   END IF
                END DO
             END DO
          END DO
       END IF
    END DO


    ELSE IF (mode.EQ.1) THEN      ! IF (mode.EQ.0) THEN


    DO proc = 0, par_size-1
       IF (proc.NE.par_rank) THEN
          DO j = 1, maxlev
             DO wlt_type = MIN(j-1,1),2**dim - 1
                DO face_type = 0, 3**dim - 1
                   CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list)
                   IF(ii > 0) THEN
                      DO WHILE (is_ok(c_pointer))
                         
                            ! transfer IDs mode (ID_of_nonpresent_node corresponds to an absent node)
                            ! these nodes were marked as old in add_ghost_DB_paralle_antea(),
                            ! so we set they real IDs now
                            num = num + 1
                            ! if ID is changed to sig/adj, the node will be moved to sig/adj list,
                            ! so we will store pointer to the node, obtain the next one and
                            ! change ID of the stored one
                            c_pointer2 = c_pointer
#ifdef TREE_NODE_POINTER_STYLE_C
                            CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list)
                            c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                            CALL DB_get_next_type_level_node (c_pointer)
#endif
                            ! add nodes which were present and
                            ! exclude non-present nodes with marked ID (if required by IGNORE_NEN flag)
                            IF (ivaluebuffer(num).NE.ID_of_nonpresent_node) THEN
                               CALL DB_get_id_by_pointer (c_pointer2, id)
                               id = IOR(ivaluebuffer(num),id)
                               CALL DB_set_id_by_pointer( c_pointer2, id )
                            ELSE
                               IF (.NOT.IGNORE_NEN) CALL DB_remove_from_list_by_pointer( c_pointer2 )
                            END IF
!!$                            CALL DB_get_coordinates_by_pointer ( c_pointer2, ixyz )
!!$                            IF (par_rank.EQ.0) PRINT *,'@@@',ivaluebuffer(num),'ixyz=',ixyz
                         
                      END DO
                   END IF
                END DO
             END DO
          END DO
       END IF
    END DO

    END IF   ! ELSE IF (mode.EQ.1) THEN






!!$    IF (par_rank.EQ.0) WRITE (*,*) 'proc',par_rank,'make_list_and_request: wrote values:',num



#ifdef COMMDEBUG__make_list_and_request  
    CLOSE (DU)                           
#endif 

    ! clean the buffers
    DEALLOCATE( nodebuffer, valuebuffer, ivaluebuffer )
#endif
  END SUBROUTINE make_list_and_request
  
  ! this is subroutine for res2vis visualization
  ! it requests unknown number of boundary nodes from other processors
  ! (this subroutine returns zero for sequential code)
  SUBROUTINE request_boundary_nodes( add_coord, add_u, add_size, var_size, jmax, prd_old )
    USE precision
    USE parallel
    USE wlt_vars     ! dim, j_lev
    INTEGER*8, POINTER :: add_coord(:) ! 1D coord of boundary nodes from other processors   
    REAL(pr), POINTER :: add_u(:,:)    ! u value of the nodes (1:n_var,iwlt)
    INTEGER, INTENT(OUT) :: add_size   ! total number of the nodes
    INTEGER, INTENT(IN) :: var_size, & ! n_var
         jmax,                       & ! maximum level to consider
         prd_old(1:dim)                ! the periodicity of the original grid (to transfer external bourders)
#ifdef MULTIPROC
    INTEGER :: i, ii, dir_type, dm, &
                      iveclocal(1:dim), &   
         t_coord(1:dim), t2_coord(1:dim), & 
         number_of_trees_to_request, tn

    INTEGER*8 :: i_pt(0:dim), t_max(1:dim)                                                                        !AR 2/23/2011! added by AR
    !!                                              !!!!!!!!!!!!!!!!!!!!!! N O T E !!!!!!!!!!!!!!!!!!!!!!!!!      !AR 2/23/2011! added by AR
    !!                                              !!! AR IS NOT SURE WHETHER                           !!!      !AR 2/23/2011! added by AR
    !!                                              !!!   i_pt, t_max   must be INTEGER*8                !!!      !AR 2/23/2011! added by AR
    !!                                              !!!   to be conservative, all of them are changed    !!!      !AR 2/23/2011! added by AR
    !!                                              !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!      !AR 2/23/2011! added by AR
         
    INTEGER, ALLOCATABLE :: tmp(:), &
         tree_to_recv(:), tree_to_recv_sorted(:)       ! trees to receive (keep face direction)
    INTEGER :: prbuff(0:par_size-1), &                 ! number of trees to receive from each processor
         startbuff(0:par_size-1), cbuff(0:par_size-1)  ! tmp storage for sorting
    
    ! nothing to do in serial mode
    IF (par_size.EQ.1) THEN
       add_size = 0
       RETURN
    END IF
    
    i_pt(0) = 1 ! 1D tree coordinate transform
    DO i=1,dim
       i_pt(i) = i_pt(i-1)*( mxyz(i)*2**(j_tree_root-1) + 1 - prd(i) )
       t_max(i) = mxyz(i)*2**(j_tree_root-1) - prd(i)
       iveclocal(i) = i-1
    END DO
    

#ifdef INTEGER8_DEBUG_AR
    WRITE (*,'(A, I4, A, 4I12, A)')     'request_boundary_nodes  par_rank=', par_rank, ' i_pt   = ', i_pt,  ' CHECK !!!!!!!!!!!!!!!'
    WRITE (*,'(A, I4, A, 3I12, A)')     'request_boundary_nodes  par_rank=', par_rank, ' t_max  = ', t_max, ' CHECK !!!!!!!!!!!!!!!'
#endif

    
    !!PRINT *, 'i_pt=',i_pt,'iveclocal=',iveclocal
    
    ! pass through the processor trees and mark ones to receive
    ALLOCATE( tmp(1:SIZE(par_proc_tree)) )
    tmp = 0
    DO i=1,SIZE(par_proc_tree)
       IF (par_proc_tree(i).EQ.par_rank) THEN
          t_coord(1:dim) = INT(MOD(i-1,i_pt(1:dim))/i_pt(0:dim-1))          
          DO dir_type=1,dim**2-1
             t2_coord(1:dim) = t_coord(1:dim) + IBITS(dir_type,iveclocal(:),1)
             IF (ALL(t2_coord(1:dim).LE.t_max(1:dim))) THEN
                ii = 1+SUM(t2_coord(1:dim)*i_pt(0:dim-1))
                IF (par_proc_tree(ii).NE.par_rank) THEN
                   tmp(ii) = tmp(ii) + 1
                END IF
             END IF
          END DO
       END IF
    END DO
    !!PRINT *,'tmp=',tmp, 'SUM(tmp)=', SUM(tmp)
    
    ! SUM (tmp) gives maximum possible number of trees to receive
    ALLOCATE( tree_to_recv(1:2*SUM(tmp)) )
    tree_to_recv = 0                           ! array of pairs (tree number, direction)
    tn = 1                                     ! index in tree_to_recv array
    DO i=1,SIZE(par_proc_tree)
       IF (par_proc_tree(i).EQ.par_rank) THEN
          t_coord(1:dim) = INT(MOD(i-1,i_pt(1:dim))/i_pt(0:dim-1))          
          DO dir_type=1,dim**2-1
             t2_coord(1:dim) = t_coord(1:dim) + IBITS(dir_type,iveclocal(:),1)
             IF (ALL(t2_coord(1:dim).LE.t_max(1:dim))) THEN
                ii = 1+SUM(t2_coord(1:dim)*i_pt(0:dim-1))
                IF (par_proc_tree(ii).NE.par_rank) THEN
                   ! this node has been already marked tmp(ii) times
!!$                   IF (par_rank.EQ.0) PRINT *, 't_coord=',t_coord, 't2_coord=',t2_coord,ii
                   
                   ! mark that tree as one to receive
                   !IF (dir_type.EQ.dim**2-1)
                   tree_to_recv(tn) = ii
                   tree_to_recv(tn+1) = dir_type
!!$                   PRINT *, 'tree_to_recv/dir=',tree_to_recv(tn),tree_to_recv(tn+1)
                   tn = tn + 2
                END IF
             END IF
          END DO
       END IF
    END DO
    !!PRINT *,'tree_to_recv=',tree_to_recv,'tn=',tn

    ! --- WARNING ---
    ! we may want to sort tree_to_recv() directions
    ! and eliminate some redundancy, e.g 3 \in (1 \cap 2) for 2D
    ! --- WARNING ---

    
    ! count the trees to receive from other processors
    ! and stack them close to the beginning of the array
    number_of_trees_to_request = 0
    prbuff(0:par_size-1) = 0
    ii = 0
    DO i=1,tn-1,2
       IF (tree_to_recv(i).GT.0) THEN
          prbuff(par_proc_tree(tree_to_recv(i))) = prbuff(par_proc_tree(tree_to_recv(i))) + 1
          number_of_trees_to_request = number_of_trees_to_request + 1
          tree_to_recv(2*number_of_trees_to_request-1) = tree_to_recv(i)
          tree_to_recv(2*number_of_trees_to_request  ) = tree_to_recv(i+1)
       END IF
    END DO
    
    ! sort trees by their processor number
    ALLOCATE( tree_to_recv_sorted(tn-1) )
    startbuff(0) = 1
    DO i=1,par_size-1
       startbuff(i) = startbuff(i-1) + prbuff(i-1)
    END DO
    cbuff = 0
    DO i=1,tn-1,2
       ii = startbuff (par_proc_tree (tree_to_recv(i))) + cbuff (par_proc_tree (tree_to_recv(i)))
       cbuff (par_proc_tree (tree_to_recv(i))) = cbuff (par_proc_tree (tree_to_recv(i))) + 1
       tree_to_recv_sorted(2*ii-1) = tree_to_recv(i)
       tree_to_recv_sorted(2*ii)   = tree_to_recv(i+1)
    END DO
!!$    PRINT *,'tree_to_recv_sorted=',tree_to_recv_sorted, &
!!$         'number_of_trees_to_request=',number_of_trees_to_request, &
!!$         'prbuff=',prbuff
    


 

#ifdef INTEGER8_DEBUG_AR
    WRITE (*,'(A, I4, A, 4I12, A, 3I12, A)')       'request_boundary_nodes  par_rank=', par_rank, ' i_pt=', i_pt, ' t_max=', t_max, ' CHECK !!!!!!!!!!!!!!!'  

    IF(ALLOCATED(tmp))                      WRITE (*,'(A, I4, A, I12)')  'request_boundary_nodes  par_rank=', par_rank, ' MAXVAL(tmp(:))                     =', MAXVAL(tmp(:))
    IF(ALLOCATED(tree_to_recv))             WRITE (*,'(A, I4, A, I12)')  'request_boundary_nodes  par_rank=', par_rank, ' MAXVAL(tree_to_recv(:))            =', MAXVAL(tree_to_recv(:))
    IF(ALLOCATED(tree_to_recv_sorted))      WRITE (*,'(A, I4, A, I12)')  'request_boundary_nodes  par_rank=', par_rank, ' MAXVAL(tree_to_recv_sorted(:))     =', MAXVAL(tree_to_recv_sorted(:))
#endif


    
    ! transfer the data
    CALL parallel_comm_bnd( add_coord, add_u, add_size,      & ! to be allocated
         tree_to_recv_sorted,                                & ! trees to request (tree number,direction)
         number_of_trees_to_request,                         & ! number of pairs
         prbuff,                                             & ! per processor number of trees to request
         var_size )                                            ! n_var

    DEALLOCATE( tree_to_recv_sorted, tree_to_recv, tmp )
#else    
    add_size = 0
#endif
  END SUBROUTINE request_boundary_nodes


  !Oleg 04.26.2011: this subrutine is added to diagnose descrepensies between sig list ans sig_id
  SUBROUTINE diagnostics_list_id(list_check,pos_l,pos_h,check_type)
    USE precision
    USE wlt_vars
    USE debug_vars
    USE parallel           ! par_size
    IMPLICIT NONE
    
    INTEGER, INTENT(IN) :: list_check
    INTEGER, INTENT (IN) :: pos_l,pos_h
    LOGICAL, INTENT(IN) :: check_type

#ifdef MULTIPROC
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1, c_pointer_tmp
    
    INTEGER :: i, j, j_d, jj, step_jj, &
         wlt_type, face_type, proc, &
         ii, ipm, idim, jxyz(dim), ixyz(dim), id
    
    DO proc = 0, par_size-1
       DO j = 1, j_mx
          DO wlt_type = MIN(j-1,1),2**dim - 1
             DO face_type = 0, 3**dim - 1
                CALL DB_get_initial_type_level_node (proc,wlt_type,j,face_type,ii,c_pointer,list_check)
                IF(ii > 0) THEN
                   DO WHILE (is_ok(c_pointer))
                      CALL DB_get_id_by_pointer (c_pointer, id)
                      IF( (check_type .AND. IBITS(id,pos_l,pos_h-pos_l+1) /= 0) .OR. (.NOT.check_type .AND. IBITS(id,pos_l,pos_h-pos_l+1) == 0))THEN  
                         CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                         WRITE(*, '("par_rank=",I4," proc=",I4, " list=",I4," id=",I4," pos=",I4," check_type=",I4," ixyz=",3(i8,1x))') par_rank, proc, list_check,pos_l,pos_h,check_type, ixyz
                         CALL parallel_finalize; STOP 'diagnostics_list_id'
                      END IF
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_next_type_level_node (proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_check)
                      c_pointer = c_pointer1  
#elif defined TREE_NODE_POINTER_STYLE_F
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                END IF
             END DO
          END DO
       END DO
    END DO
#endif
   
  END SUBROUTINE diagnostics_list_id

  !variables needed to be setup before called:
  ! nxyz_DB
  ! prd
  ! lists 
  SUBROUTINE setup_face_lines(proc_l,proc_h)
    USE wlt_trns_vars
    USE wlt_vars
    USE debug_vars    !timers
    USE parallel 
    USE util_vars 
    IMPLICIT NONE
    INTEGER, INTENT(IN), OPTIONAL :: proc_l, proc_h   ! for processors [proc_l, proc_h]
    DECLARE_NODE_POINTER :: c_pointer, c_pointer1
  
    INTEGER  :: idim, i, j, j_df, proc, i_list!, j_lv
    INTEGER, DIMENSION(dim) :: face, ixyz
    INTEGER :: wlt_type, face_type,  ii
    INTEGER :: proc_l_, proc_h_
  
    INTEGER :: i_line
    INTEGER, DIMENSION(0:dim) :: i_p
    INTEGER, DIMENSION(nvarI_nwlt: nvarI_jD) :: iaux
    INTEGER :: ext_proc 
 
    INTEGER, ALLOCATABLE, DIMENSION(:,:,:,:,:,:) :: lines_count 
    INTEGER, ALLOCATABLE, DIMENSION(:,:)         :: lineID        !ERIC: should this be global with indx_wrklines? 
    INTEGER :: ONE(dim)
    INTEGER :: itmp1, itmpID, itmpCount, itmpLength, ierr
 CALL timer_start(11) 
    !DEBUG
  
    proc_l_ = 0
    proc_h_ = par_size-1
    IF (PRESENT(proc_l)) proc_l_ = proc_l
    IF (PRESENT(proc_h)) proc_h_ = proc_h
  
    ! initialize
    ONE(:) = 1
 
    !ERIC: only required if we move to ixyz_line being a universal coordinate, not just ixyz(idim)
    i_p(0) = 1
    DO i=1,dim
       i_p(i) = i_p(i-1)*(1+nxyz_DB(i))
    END DO

 
    ! allocate to the size of the largest face
    ! face: dim number of faces
    ! line: line number
    ! list: list_sig=1, list_gho=2
    ! proc: internal=0, external=1,
    ! j_level
    ! j_df
    ALLOCATE(lines_count(1:dim,1:PRODUCT(nxyz_DB(:) + ONE(:) - prd(:))/MINVAL(nxyz_DB(:)+ONE(:)-prd(:)),1:2,0:1,1:j_lev,0:j_lev)  )  !might be able to get rid of lists, but organize by j_df = 0 for list_gho
    lines_count(:,:,:,:,:,:) = 0

    IF(ALLOCATED(lineID)) DEALLOCATE(lineID)
    IF(ALLOCATED(num_wrk_lines)) DEALLOCATE(num_wrk_lines)
    ALLOCATE(lineID(1:dim,1:PRODUCT(nxyz_DB(:) + ONE(:) - prd(:))/MINVAL(nxyz_DB(:)+ONE(:)-prd(:)) ))  
    ALLOCATE(num_wrk_lines(0:dim))
    lineID(:,:) = 0
    num_wrk_lines(:) = 0
 
    !DIAGNOSTIC:
    !PRINT *, '====== Setup Working_Lines: ====='
    !PRINT *, 'faces:      ', dim
    !PRINT *, 'max_lines:  ', PRODUCT(nxyz_DB(:) + ONE(:) - prd(:))/MINVAL(nxyz_DB(:)+ONE(:)-prd(:)) 
    !PRINT *, 'j_levels:   ', j_lev
    !PRINT *, '================================='
  
    !counting  ERIC: might be able to use indx_DB for this 
    DO proc = proc_l_, proc_h_ !ERIC: proc?
       ext_proc = 0
       IF(proc .NE. par_rank) ext_proc = 1 !if points are internal (0) or external (1)
       DO j = 1, j_lev   !ERIC: how to keep track of j_level and j_level of the line, do we need a j_line?
          DO wlt_type = MIN(j-1,1),2**dim-1
          !DO wlt_type = MIN(1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                DO i_list = list_sig,list_gho
                       !  PRINT *, 'list_sig',list_sig,'list_gho',list_gho,'list =',i_list 
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, i_list)
                      !   PRINT *, 'ii', ii
                IF(ii > 0) THEN
                     
                   DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_jD, nvarI_jD, j_df )  !is there a better way to extract this info?
                      !PRINT *, 'proc check', par_rank, proc
                      !PRINT *, 'j_df',j_df
                      !j_df = 1
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )  !ERIC: are these on the j_mx level?
                      !PRINT *, 'ixyz', ixyz(:), 'j', j
                      DO idim = 1,dim
                         !PRINT *, 'DIMENSION=',idim 
                         !PRINT *, 'term1', INT(dim/3),(nxyz_DB((MOD(idim,dim)+1))+1-prd((MOD(idim,dim)+1))),ixyz(MOD(idim+1,dim)+1)
                         !PRINT *, 'term2', INT(dim/2),ixyz(MOD(idim,dim)+1)
                         i_line = INT(dim/3)*(nxyz_DB((MOD(idim,dim)+1))+1-prd((MOD(idim,dim)+1)))*ixyz(MOD(idim+1,dim)+1) + INT(dim/2)*ixyz(MOD(idim,dim)+1) + 1 
                         IF(SUM(lines_count(idim,i_line,:,:,:,:)).EQ.0) THEN ! add new line ID
                            num_wrk_lines(idim) = num_wrk_lines(idim) + 1
                            lineID(idim,i_line) = num_wrk_lines(idim) 
                         END IF
                         lines_count(idim,i_line,i_list,ext_proc,j,j_df) = lines_count(idim,i_line,i_list,ext_proc,j,j_df) + 1
                      END DO
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, i_list)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                     PRINT *, 'ERROR: working_lines not compatible with TREE_NODE_POINTER_STYLE_F'
                     EXIT
                     ! j_df = c_pointer%ival(nvarI_jD)
                     ! lines_count(LINE,FACE,list_sig,PROC,j,j_df) = lines_count(LINE,FACE,list_sig,PROC,j,j_df) + 1
                     ! CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                     
                END IF
                END DO !lists
             END DO
          END DO
       END DO
    END DO
  
    !DIAGNOSTIC
    itmp1=SUM(lines_count(1,:,list_sig,0,:,:))
    CALL parallel_global_sum(INTEGER=itmp1)
    !IF(par_rank ==0) THEN
    IF(.FALSE.) THEN
       PRINT *, ''
       PRINT *, '====== list_sig counts: ====='
       PRINT *, 'line count: num_wrk_lines(0:dim)', num_wrk_lines
       DO idim = 1,dim
          PRINT *, 'nwlt():', idim, SUM(lines_count(idim,:,list_sig,0,:,:))
       END DO
       PRINT *, 'nwlt(on_proc):', par_rank, SUM(lines_count(1,:,list_sig,0,:,:))
       PRINT *, 'nwlt(off_proc):', par_rank, SUM(lines_count(1,:,list_sig,1,:,:))
       PRINT *, 'nwlt(global):', par_rank, itmp1 
       DO j = 1,j_lev
          PRINT *, 'nwlt(j_lev):', j, SUM(lines_count(1,:,list_sig,0,j,:))
       END DO
       DO j = 0,j_lev
          PRINT *, 'nwlt(j_df):', j, SUM(lines_count(1,:,list_sig,0,:,j))
       END DO
       PRINT *, '================================='
       PRINT *, ''
       PRINT *, '====== list_gho counts: ====='
       DO idim = 1,dim
          PRINT *, 'nwlt():', idim, SUM(lines_count(idim,:,list_gho,:,:,:))
       END DO
       PRINT *, 'nwlt(off_proc):', par_rank, SUM(lines_count(1,:,list_gho,1,:,:))
       DO j = 1,j_lev
          PRINT *, 'nwlt(j_lev):', j, SUM(lines_count(1,:,list_gho,:,j,:))
       END DO
       DO j = 0,j_lev
          PRINT *, 'nwlt(j_df):', j, SUM(lines_count(1,:,list_gho,:,:,j))
       END DO
       PRINT *, '================================='
    END IF
  
        !OPEN (948, FILE ='test.log', FORM='formatted', STATUS='unknown')
  
       !DO i_line = 0,PRODUCT(nxyz_DB(:) + ONE(:) - prd(:))/(nxyz_DB(2)+1-prd(2)) -1
       !   WRITE(948, ADVANCE='YES', FMT='(I5)') SUM(lines_count(2,i_line,:,:,:,:)) 
       !END DO
       !CLOSE(948)
  
    ! Set up working_lines_(DB) 
    !initialize
    !indx_working_lines(lineID,j_lev,list)%data%p(ii)
    !PRINT *, 'Setting up indx_wrklines, proc', par_rank
    IF(ALLOCATED(indx_wrklines)) THEN   !release line_data memory before deallocating
       DO i_line = 1,SIZE(indx_wrklines(1,list_sig,0,:))
          DO ext_proc = 0,1
             DO i_list = list_sig,list_gho
                DO j = 1,SIZE(indx_wrklines(:,list_sig,0,i_line))
                   DEALLOCATE(indx_wrklines(j,i_list,ext_proc,i_line)%p)
                END DO
             END DO
          END DO
       END DO
       DEALLOCATE(indx_wrklines)  !ERIC: deallocating associated pointers?
    END IF

    ALLOCATE(indx_wrklines(1:j_lev,1:2,0:1,1:SUM(num_wrk_lines)))    !ERIC: is there a more efficient way to deal with the lists? 
    indx_wrklines(:,:,:,:)%length  = 0  
    indx_wrklines(:,:,:,:)%counter = 0   !possibly merge with %length once debugged

    !PRINT *, 'Initializing indx_wrklines, proc', par_rank
    itmpID = 0
    DO idim = 1,dim
       DO i_line = 1,PRODUCT(nxyz_DB(:) + ONE(:) - prd(:))/(nxyz_DB(idim)+1-prd(idim))            !go through all nonadaptive face points in that dimension
          IF( SUM(lines_count(idim,i_line,:,:,:,:) ) .NE. 0) THEN       !this is a new line NOTE: there is at least one internal or external point on some list, at some j_lev
             itmpID = lineID(idim,i_line) + SUM(num_wrk_lines(0:idim-1))
             !PRINT *, 'idim',idim,'i_line',i_line,'itmpID',itmpID
             DO j = 1,j_lev 
                DO i_list = 1,2
                   DO ext_proc = 0,1
                      itmp1 = SUM(lines_count(idim,i_line,i_list,ext_proc,j,0:j_lev)) !ERIC: j_df is line data, not a queary index  ! number of points on the line
                      !PRINT *, 'points on line', itmp1 
                      indx_wrklines(j,i_list,ext_proc,itmpID)%length = itmp1        
                      !ALLOCATE(indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmp1))
                      ALLOCATE(indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmp1,1:4))  
                   END DO
                END DO
             END DO
          END IF
       END DO
    END DO

!    DEALLOCATE(lines_count)


    !Populate index
    !PRINT *, 'Populating indx_wrklines, proc', par_rank
    DO proc = proc_l_, proc_h_ !ERIC: proc?
       ext_proc = 0
       IF(proc .NE. par_rank) ext_proc = 1 !if points are internal (0) or external (1)
       DO j = 1, j_lev   !ERIC: is this right, c/f wlt_type in trns_aux (i reckon its because of the j_levels to transform)?  !ERIC: how to keep track of j_level and j_level of the line, do we need a j_line?
          !DO wlt_type = MIN(1,1),2**dim-1
          DO wlt_type = MIN(j-1,1),2**dim-1
             DO face_type = 0, 3**dim - 1
                DO i_list = list_sig,list_gho
                       !  PRINT *, 'list_sig',list_sig,'list_gho',list_gho,'list =',i_list 
                CALL DB_get_initial_type_level_node (proc, wlt_type, j, face_type, ii, c_pointer, i_list)
                      !   PRINT *, 'ii', ii
                IF(ii > 0) THEN
                     
                   DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_jD, iaux(nvarI_nwlt:nvarI_jD) )  !is there a better way to extract this info?
                      !PRINT *, 'iaux',iaux, 'c_pointer', c_pointer
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )  !ERIC: are these on the j_mx level?
                 !     IF(i_list == list_gho) PRINT *, 'gho pointer setup',c_pointer
                 !     IF(i_list == list_gho) PRINT *, 'gho ixyz setup ',ixyz
                      DO idim = 1,dim
                         i_line = INT(dim/3)*(nxyz_DB((MOD(idim,dim)+1))+1-prd((MOD(idim,dim)+1)))*ixyz(MOD(idim+1,dim)+1) + INT(dim/2)*ixyz(MOD(idim,dim)+1) + 1 
                         itmpID = lineID(idim,i_line) + SUM(num_wrk_lines(0:idim-1))


                         !***** ORDER POINTS******* ERIC: NOT UPDATED TO NEW FORM
                         itmpCount = 1
                         itmpLength = indx_wrklines(j,i_list,ext_proc,itmpID)%length
                         DO WHILE(itmpCount < indx_wrklines(j,i_list,ext_proc,itmpID)%counter+1  &!itmpLength &
                            .AND. ixyz(idim) > indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount,INDX_IXYZLINE)  ) ! 1 - ixyz_line
                            itmpCount = itmpCount + 1
                         END DO
                         !!shift 
                         indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount+1:itmpLength,INDX_IXYZLINE) = indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount:itmpLength-1,INDX_IXYZLINE)  
                         indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount+1:itmpLength,INDX_ILOC)     = indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount:itmpLength-1,INDX_ILOC)      
                         indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount+1:itmpLength,INDX_NPTR)     = indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount:itmpLength-1,INDX_NPTR)       
                         indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount+1:itmpLength,INDX_JDF)      = indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount:itmpLength-1,INDX_JDF)     
                         !**************************
                         
                         !this way the counting method works for both ordered and non-ordered points
                         indx_wrklines(j,i_list,ext_proc,itmpID)%counter = indx_wrklines(j,i_list,ext_proc,itmpID)%counter + 1 !ERIC: %counter ought to be equal to %length at the end
                         !****Random Ordering******
                         !itmpCount = indx_wrklines(j,i_list,ext_proc,itmpID)%counter
                         !*************************

                         indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount,INDX_IXYZLINE) = ixyz(idim)    ! ixyz coordinate in the direction of the line
                         indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount,INDX_ILOC)     = iaux(nvarI_nwlt) + indx_DB(j_lev,wlt_type,face_type,j)%shift !ERIC: check 1...nwlt index !ERIC: there are issues with this shift vis-a-vis the shift used in diff_aux 
                         indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount,INDX_JDF)      = iaux(nvarI_jD)
                         indx_wrklines(j,i_list,ext_proc,itmpID)%p(itmpCount,INDX_NPTR)     = c_pointer     ! C/C++ pointer

                      END DO
                      CALL DB_get_next_type_level_node (proc, wlt_type, j, face_type, c_pointer, c_pointer1, i_list)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                     PRINT *, 'ERROR: working_lines not compatible with TREE_NODE_POINTER_STYLE_F'
                     EXIT
                     ! j_df = c_pointer%ival(nvarI_jD)
                     ! lines_count(LINE,FACE,list_sig,PROC,j,j_df) = lines_count(LINE,FACE,list_sig,PROC,j,j_df) + 1
                     ! CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO
                     
                END IF
                END DO !lists
             END DO
          END DO
       END DO
    END DO


    DEALLOCATE(lines_count)
    !Diagnostic
    ierr = 0
    DO itmpID = 1,SUM(num_wrk_lines)
       DO j = 1,j_lev
          DO i_list = 1,2
             DO ext_proc = 0,1
                IF(indx_wrklines(j,i_list,ext_proc,itmpID)%counter .NE. indx_wrklines(j,i_list,ext_proc,itmpID)%length) THEN  !FAIL 
                   PRINT *, ''
                   PRINT *, 'ERROR indx_wrk_lines: proc', par_rank
                   PRINT *, ' at (itmpID,j,i_list)', itmpID,j,i_list  
                   PRINT *, 'indx_wrk_lines()%length', indx_wrklines(j,i_list,ext_proc,itmpID)%length
                   PRINT *, 'indx_wrk_lines()%counter',indx_wrklines(j,i_list,ext_proc,itmpID)%counter
                   ierr = 1
                END IF
             END DO
          END DO
       END DO
    END DO

    IF(ierr==0) THEN
       !PRINT *, 'PASS counter check'
    ELSE
       PRINT *, 'FAIL counter check'
       PAUSE
    END IF


    PRINT *, 'number of lines on proc', par_rank, num_wrk_lines(1:dim)
    CALL timer_stop(11) 
  END SUBROUTINE setup_face_lines

END MODULE db_tree



!-------------------------------------------------------!
! define whether to use C or Fortran style node pointer !
#ifdef TREE_NODE_POINTER_STYLE_C
#undef TREE_NODE_POINTER_STYLE_C
#endif
#ifdef TREE_NODE_POINTER_STYLE_F
#undef TREE_NODE_POINTER_STYLE_F
#endif
#ifdef DECLARE_NODE_POINTER
#undef DECLARE_NODE_POINTER
#endif
! define whether to use C or Fortran style node pointer !
!-------------------------------------------------------!
