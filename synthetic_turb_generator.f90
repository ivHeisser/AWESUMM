!Reference: Shur et al. Flow Turbulence Combust (2014) 93:63–92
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

MODULE synthetic_turb_generator

  USE precision
  USE equations_compressible
  USE URANS_compressible 
  USE SGS_util
  USE field
  USE error_handling

  LOGICAL, PROTECTED :: STG_flag
  REAL (pr), PRIVATE :: alpha_stg, beta_stg, delta99
  REAL (pr), PRIVATE :: U_ref
  INTEGER, PROTECTED :: n_modes, stg_ransmodel
  INTEGER, PRIVATE   :: BL_type ! 0: boundary layer; 1: channel
  INTEGER, PROTECTED   :: STG_indx! x index at j_mx for the STG plane

  PUBLIC :: STG_read_input, STG_aux_vec_fluc

  PRIVATE :: &
    length_rans, &
    length_cut, &
    set_wave_numbers, &
    random_mode_vector, &
    random_mode_scalar

CONTAINS

  SUBROUTINE STG_read_input()
    IMPLICIT NONE

    STG_flag = .FALSE.
    call input_logical    ('STG_flag',STG_flag,'default',       '   STG_flag: T to turn on synthetic turbulence generator (STG)') 

    IF (STG_flag) THEN

    alpha_stg=0.025_pr
    call input_real    ('alpha_stg',alpha_stg,'stop',       '   alpha_stg: parameter for wave number geometric series in STG module') 
    beta_stg=0.5_pr
    call input_real    ('beta_stg',beta_stg,'stop',       '   beta_stg: parameter for wave number geometric series in STG module') 
    delta99=1.0_pr
    call input_real    ('delta99',delta99,'stop',       '   delta99: BL thickness for the inflow profile in STG module') 

    U_ref=1.0_pr
    call input_real    ('U_ref',U_ref,'default',       '   U_ref: parameter for the reference velocity in STG module') 

    n_modes=401
    call input_integer    ('n_modes',n_modes,'stop',       '   n_modes: total number of Fourier modes in STG module') 

    stg_ransmodel = compressible_SA
    call input_integer    ('stg_ransmodel',stg_ransmodel,'default',       '   stg_ransmodel: RANS variable inflow profiles for STG module') 
    !----------SANITY CHECK----------
    IF (stg_ransmodel /= compressible_SA .AND. stg_ransmodel /= compressible_KOMET) THEN
      CALL error('stg_ransmodel /= compressible_SA and compressible_KOMET! Currently the STG module has only implemented required RANS variable inflow profiles for the S-A model and the k-omega SST model')
    END IF

    BL_type = 0
    call input_integer    ('BL_type',BL_type,'default',       '   BL_type: 0: boundary layer; 1: channel') 

    IF(BL_type == 1) THEN 
     STG_indx = 0
     call input_integer    ('STG_indx',STG_indx,'default',       '   STG_indx: x index at j_mx for the STG plane') 
    END IF

    END IF !STG_flag
    
  END SUBROUTINE STG_read_input

  SUBROUTINE STG_aux_vec_fluc(nlocal, aux_vec_fluc, jlev, dt_flag)
    USE db_tree
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal, jlev
    LOGICAL, INTENT(IN), OPTIONAL :: dt_flag
    LOGICAL :: dt_flag_tmp
    REAL (pr), DIMENSION(nlocal,dim) :: aux_vec_fluc
    REAL (pr), DIMENSION(nlocal,dim) :: pos_vec 
    REAL (pr), DIMENSION(nlocal) :: l_e, l_eta, l_cut
    REAL (pr), DIMENSION(nlocal) :: f_eta, f_cut, eng_spectrum, amp_modes, amp_modes_sum, tmp_array
    REAL (pr) :: pos_vec_dt
    REAL (pr) :: tmp, tmp1, tmp2, tmp3

    INTEGER :: ie, i, i_mod, shift
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nlocal) :: iloc

    LOGICAL, SAVE  :: header_flag = .TRUE.
    REAL (pr), SAVE :: ke_min = 1.0e+05_pr
    REAL (pr), SAVE :: kcut_max = 0.0_pr
    REAL (pr), ALLOCATABLE, DIMENSION(:), SAVE :: kn

    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: d_vector, sigma_vector
    REAL (pr), ALLOCATABLE, DIMENSION(:), SAVE :: phi_scalar

    INTEGER :: j, idim, ii, k, proc
    INTEGER :: wlt_type, ixyz(dim)
#ifdef TREE_NODE_POINTER_STYLE_C
    INTEGER(pointer_pr) :: c_pointer, c_pointer1      ! pointer to node of tree structure (integer in C/C++)
#elif defined TREE_NODE_POINTER_STYLE_F
    TYPE(node), POINTER :: c_pointer, c_pointer1      ! (Fortran's native pointer)
#endif

    REAL (pr) :: floor

    dt_flag_tmp = .FALSE.
    IF(PRESENT(dt_flag)) dt_flag_tmp = dt_flag

    floor = 1.0e-12

    CALL length_cut(nlocal, l_cut)
    CALL length_rans(nlocal, l_e, l_eta, jlev)

    !CALL print_extrema(l_cut(1:nlocal),nlocal, 'l_cut ')
    !CALL print_extrema(l_e(1:nlocal),nlocal, 'l_e ')
    !CALL print_extrema(l_eta(1:nlocal),nlocal, 'l_eta ')

    IF (header_flag) THEN

    IF(BL_type == 0) THEN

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
               IF( face(1) == -1 .AND. ABS(face(2)) /= 1 ) THEN  ! inlet except corner points
                 tmp = 2.0_pr*pi/MAXVAL(l_e(iloc(1:nloc)))
                 IF (ke_min .GT. tmp) ke_min = tmp
                 tmp = 2.0_pr*pi/MINVAL(l_cut(iloc(1:nloc)))
                 IF (kcut_max .LT. tmp) kcut_max = tmp
               END IF
            END IF
         END IF
      END DO

    ELSE IF(BL_type == 1) THEN

      DO proc = par_rank, par_rank !0, par_size-1
         DO j = 1, j_mx
            DO face_type = 0, 3**dim - 1
               DO wlt_type = MIN(j-1,1),2**dim-1
                  CALL DB_get_initial_type_level_node(proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                  IF(ii > 0) THEN

                     DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                        CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
                        CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                        IF(ixyz(1) == STG_indx .AND. ixyz(2) /= 0 .AND. ixyz(2) /= mxyz(2)*2**(j_mx-1)) THEN ! left boundary for periodicity in x
                          tmp = 2.0_pr*pi/l_e(i)
                          IF (ke_min .GT. tmp) ke_min = tmp
                          tmp = 2.0_pr*pi/l_cut(i)
                          IF (kcut_max .LT. tmp) kcut_max = tmp
                        END IF
                        CALL DB_get_next_type_level_node(proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                        c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                        i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
                        CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                        IF(ixyz(1) == STG_indx .AND. ixyz(2) /= 0 .AND. ixyz(2) /= mxyz(2)*2**(j_mx-1)) THEN ! left boundary for periodicity in x
                          tmp = 2.0_pr*pi/l_e(i)
                          IF (ke_min .GT. tmp) ke_min = tmp
                          tmp = 2.0_pr*pi/l_cut(i)
                          IF (kcut_max .LT. tmp) kcut_max = tmp
                        END IF
                        CALL DB_get_next_type_level_node (c_pointer)
#endif
                     END DO

                  END IF
               END DO
            END DO
         END DO
      END DO

    END IF !BL_type

      CALL parallel_global_sum (REALMINVAL=ke_min)
      IF (par_rank .EQ. 0) PRINT *, 'ke_min', ke_min 
      CALL set_wave_numbers(kn, ke_min) !ke_min and kn are common for all ranks and not changed with time

      !print estimated kcut_max
      CALL parallel_global_sum (REALMAXVAL=kcut_max)
      IF (par_rank .EQ. 0) PRINT *, 'kcut_max', kcut_max

      CALL random_mode_scalar( phi_scalar, 84567 )
      CALL random_mode_vector( d_vector, 618 )
      CALL random_mode_vector( sigma_vector, 1644 )

      DO i_mod=1,n_modes
        sigma_vector(i_mod,1:dim) = sigma_vector(i_mod,1:dim) - SUM(sigma_vector(i_mod,1:dim)*d_vector(i_mod,1:dim),DIM=1)*d_vector(i_mod,1:dim) !find sigma normal to d
        sigma_vector(i_mod,1:dim) = sigma_vector(i_mod,1:dim)/SQRT(SUM(sigma_vector(i_mod,1:dim)**2,DIM=1)) !normalized sigma
        phi_scalar(i_mod) = phi_scalar(i_mod)*2.0_pr*pi !rescale phi to [0,2pi)
      END DO

      header_flag = .FALSE.
    END IF !header_flag

    !CALL print_extrema(kn(1:n_modes), n_modes, 'kn(n_modes) ')
    !DO i=1,dim
    !  IF(par_rank .EQ. 0) PRINT *, 'dim = ', i
    !  CALL print_extrema(d_vector(1:n_modes,i), n_modes, 'd_vector(n_modes) ')
    !  CALL print_extrema(sigma_vector(1:n_modes,i), n_modes, 'sigma_vector(n_modes) ')
    !END DO
    !CALL print_extrema(phi_scalar(1:n_modes), n_modes, 'phi_scalar(n_modes) ')

    amp_modes_sum = 0.0_pr
    aux_vec_fluc = 0.0_pr

  DO i_mod = 1,n_modes

  IF(BL_type == 0) THEN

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
               IF( face(1) == -1 .AND. ABS(face(2)) /= 1 ) THEN  ! inlet except corner points

                 DO i=1,dim
                   pos_vec(iloc(1:nloc),i) = u(iloc(1:nloc),n_map(i))
                 END DO
                 pos_vec(iloc(1:nloc),1) = ke_min/kn(i_mod)*(pos_vec(iloc(1:nloc),1) - U_ref*t)
                 IF(dt_flag_tmp) pos_vec_dt = ke_min/kn(i_mod)*(-U_ref)
                 f_eta(iloc(1:nloc)) = EXP(-(12.0_pr*kn(i_mod)*l_eta(iloc(1:nloc))/2.0_pr/pi)**2)
                 WHERE( 0.9*2.0_pr*pi/l_cut(iloc(1:nloc)) < kn(i_mod) )
                   f_cut(iloc(1:nloc)) = EXP(-(4.0_pr*(kn(i_mod) - 0.9*2.0_pr*pi/l_cut(iloc(1:nloc)))*l_cut(iloc(1:nloc))/2.0_pr/pi)**3)
                 ELSEWHERE
                   f_cut(iloc(1:nloc)) = 1.0_pr
                 ENDWHERE
                 eng_spectrum(iloc(1:nloc)) = (kn(i_mod)*l_e(iloc(1:nloc))/2.0_pr/pi)**4 &
                                              /(1.0_pr+2.4_pr*(kn(i_mod)*l_e(iloc(1:nloc))/2.0_pr/pi)**2)**(17.0_pr/6.0_pr)*f_eta(iloc(1:nloc))*f_cut(iloc(1:nloc))
                 amp_modes(iloc(1:nloc)) = eng_spectrum(iloc(1:nloc))*kn(i_mod)*alpha_stg
                 amp_modes_sum(iloc(1:nloc)) = amp_modes_sum(iloc(1:nloc)) + amp_modes(iloc(1:nloc))

                 tmp_array = 0.0_pr
                 DO i=1,dim
                   tmp_array(iloc(1:nloc)) = tmp_array(iloc(1:nloc)) + d_vector(i_mod,i)*pos_vec(iloc(1:nloc),i)
                 END DO
                 DO i=1,dim
                   IF(.NOT.(dt_flag_tmp)) THEN
                   aux_vec_fluc(iloc(1:nloc),i) = aux_vec_fluc(iloc(1:nloc),i) + SQRT(amp_modes(iloc(1:nloc))) &
                                                  *(sigma_vector(i_mod,i)*COS(kn(i_mod)*tmp_array(iloc(1:nloc))+phi_scalar(i_mod)))
                   ELSE
                   aux_vec_fluc(iloc(1:nloc),i) = aux_vec_fluc(iloc(1:nloc),i) + SQRT(amp_modes(iloc(1:nloc))) &
                                                  *(-sigma_vector(i_mod,i)*SIN(kn(i_mod)*tmp_array(iloc(1:nloc))+phi_scalar(i_mod))*kn(i_mod)*d_vector(i_mod,1)*pos_vec_dt)
                   END IF
                 END DO
                 
               END IF
            END IF
         END IF
      END DO !face_type

  ELSE IF(BL_type == 1) THEN

    DO proc = par_rank, par_rank !0, par_size-1
       DO j = 1, j_mx
          DO face_type = 0, 3**dim - 1
             DO wlt_type = MIN(j-1,1),2**dim-1
                CALL DB_get_initial_type_level_node(proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                IF(ii > 0) THEN

                   DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                      IF(ixyz(1) == STG_indx .AND. ixyz(2) /= 0 .AND. ixyz(2) /= mxyz(2)*2**(j_mx-1)) THEN ! left boundary for periodicity in x
                        DO idim=1,dim
                          pos_vec(i,idim) = u(i,n_map(idim))
                        END DO
                        pos_vec(i,1) = ke_min/kn(i_mod)*(pos_vec(i,1) - U_ref*t)
                        IF(dt_flag_tmp) pos_vec_dt = ke_min/kn(i_mod)*(-U_ref)
                        f_eta(i) = EXP(-(12.0_pr*kn(i_mod)*l_eta(i)/2.0_pr/pi)**2)
                        IF( 0.9*2.0_pr*pi/l_cut(i) < kn(i_mod) ) THEN
                          f_cut(i) = EXP(-(4.0_pr*(kn(i_mod) - 0.9*2.0_pr*pi/l_cut(i))*l_cut(i)/2.0_pr/pi)**3)
                        ELSE
                          f_cut(i) = 1.0_pr
                        END IF
                        eng_spectrum(i) = (kn(i_mod)*l_e(i)/2.0_pr/pi)**4 &
                                                     /(1.0_pr+2.4_pr*(kn(i_mod)*l_e(i)/2.0_pr/pi)**2)**(17.0_pr/6.0_pr)*f_eta(i)*f_cut(i)
                        amp_modes(i) = eng_spectrum(i)*kn(i_mod)*alpha_stg
                        amp_modes_sum(i) = amp_modes_sum(i) + amp_modes(i)

                        tmp_array = 0.0_pr
                        DO idim=1,dim
                          tmp_array(i) = tmp_array(i) + d_vector(i_mod,idim)*pos_vec(i,idim)
                        END DO
                        DO idim=1,dim
                          IF(.NOT.(dt_flag_tmp)) THEN
                          aux_vec_fluc(i,idim) = aux_vec_fluc(i,idim) + SQRT(amp_modes(i)) &
                                                         *(sigma_vector(i_mod,idim)*COS(kn(i_mod)*tmp_array(i)+phi_scalar(i_mod)))
                          ELSE
                          aux_vec_fluc(i,idim) = aux_vec_fluc(i,idim) + SQRT(amp_modes(i)) &
                                                         *(-sigma_vector(i_mod,idim)*SIN(kn(i_mod)*tmp_array(i)+phi_scalar(i_mod))*kn(i_mod)*d_vector(i_mod,1)*pos_vec_dt)
                          END IF
                        END DO
                      END IF
                      CALL DB_get_next_type_level_node(proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                      IF(ixyz(1) == STG_indx .AND. ixyz(2) /= 0 .AND. ixyz(2) /= mxyz(2)*2**(j_mx-1)) THEN ! left boundary for periodicity in x
                        DO idim=1,dim
                          pos_vec(i,idim) = u(i,n_map(idim))
                        END DO
                        pos_vec(i,1) = ke_min/kn(i_mod)*(pos_vec(i,1) - U_ref*t)
                        IF(dt_flag_tmp) pos_vec_dt = ke_min/kn(i_mod)*(-U_ref)
                        f_eta(i) = EXP(-(12.0_pr*kn(i_mod)*l_eta(i)/2.0_pr/pi)**2)
                        IF( 0.9*2.0_pr*pi/l_cut(i) < kn(i_mod) ) THEN
                          f_cut(i) = EXP(-(4.0_pr*(kn(i_mod) - 0.9*2.0_pr*pi/l_cut(i))*l_cut(i)/2.0_pr/pi)**3)
                        ELSE
                          f_cut(i) = 1.0_pr
                        END IF
                        eng_spectrum(i) = (kn(i_mod)*l_e(i)/2.0_pr/pi)**4 &
                                                     /(1.0_pr+2.4_pr*(kn(i_mod)*l_e(i)/2.0_pr/pi)**2)**(17.0_pr/6.0_pr)*f_eta(i)*f_cut(i)
                        amp_modes(i) = eng_spectrum(i)*kn(i_mod)*alpha_stg
                        amp_modes_sum(i) = amp_modes_sum(i) + amp_modes(i)

                        tmp_array = 0.0_pr
                        DO idim=1,dim
                          tmp_array(i) = tmp_array(i) + d_vector(i_mod,idim)*pos_vec(i,idim)
                        END DO
                        DO idim=1,dim
                          IF(.NOT.(dt_flag_tmp)) THEN
                          aux_vec_fluc(i,idim) = aux_vec_fluc(i,idim) + SQRT(amp_modes(i)) &
                                                         *(sigma_vector(i_mod,idim)*COS(kn(i_mod)*tmp_array(i)+phi_scalar(i_mod)))
                          ELSE
                          aux_vec_fluc(i,idim) = aux_vec_fluc(i,idim) + SQRT(amp_modes(i)) &
                                                         *(-sigma_vector(i_mod,idim)*SIN(kn(i_mod)*tmp_array(i)+phi_scalar(i_mod))*kn(i_mod)*d_vector(i_mod,1)*pos_vec_dt)
                          END IF
                        END DO
                      END IF
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO

                END IF
             END DO
          END DO
       END DO
    END DO

  END IF !BL_type

  END DO !n_modes

    tmp1 = 0.0_pr
    tmp2 = 0.0_pr
    tmp3 = 0.0_pr

  IF(BL_type == 0) THEN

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
             IF( face(1) == -1 .AND. ABS(face(2)) /= 1 ) THEN  ! inlet except corner points
               DO i=1,dim
                 aux_vec_fluc(iloc(1:nloc),i) = 2.0_pr*SQRT(1.5_pr)/SQRT(amp_modes_sum(iloc(1:nloc))+floor)*aux_vec_fluc(iloc(1:nloc),i)

                 !tmp1 = tmp1 + SUM( aux_vec_fluc(iloc(1:nloc),i))
               END DO

               !PRINT *, 'par_rank ', par_rank, 'SUM of amp_modes_sum: ', SUM(amp_modes_sum(iloc(1:nloc)))
               !tmp2 = tmp2 + SUM( amp_modes_sum(iloc(1:nloc)))

             END IF
          END IF
       END IF
    END DO

  ELSE IF(BL_type == 1) THEN

    DO proc = par_rank, par_rank !0, par_size-1
       DO j = 1, j_mx
          DO face_type = 0, 3**dim - 1
             DO wlt_type = MIN(j-1,1),2**dim-1
                CALL DB_get_initial_type_level_node(proc,wlt_type,j,face_type,ii,c_pointer,list_sig)
                IF(ii > 0) THEN

                   DO WHILE (is_ok(c_pointer))
#ifdef TREE_NODE_POINTER_STYLE_C
                      CALL DB_get_ifunction_by_pointer( c_pointer, nvarI_nwlt, nvarI_nwlt, i ) ! indx for inverse mapping
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                      IF(ixyz(1) == STG_indx .AND. ixyz(2) /= 0 .AND. ixyz(2) /= mxyz(2)*2**(j_mx-1)) THEN ! left boundary for periodicity in x
                        DO idim=1,dim
                          aux_vec_fluc(i,idim) = 2.0_pr*SQRT(1.5_pr)/SQRT(amp_modes_sum(i)+floor)*aux_vec_fluc(i,idim)
                        END DO
                      END IF
                      CALL DB_get_next_type_level_node(proc,wlt_type,j,face_type,c_pointer,c_pointer1,list_sig)
                      c_pointer = c_pointer1
#elif defined TREE_NODE_POINTER_STYLE_F
                      i = c_pointer%ival( nvarI_nwlt ) ! indx for inverse mapping
                      CALL DB_get_coordinates_by_pointer ( c_pointer, ixyz )
                      IF(ixyz(1) == STG_indx .AND. ixyz(2) /= 0 .AND. ixyz(2) /= mxyz(2)*2**(j_mx-1)) THEN ! left boundary for periodicity in x
                        DO idim=1,dim
                          aux_vec_fluc(i,idim) = 2.0_pr*SQRT(1.5_pr)/SQRT(amp_modes_sum(i)+floor)*aux_vec_fluc(i,idim)
                        END DO
                      END IF
                      CALL DB_get_next_type_level_node (c_pointer)
#endif
                   END DO

                END IF
             END DO
          END DO
       END DO
    END DO

  END IF !BL_type

    !CALL parallel_global_sum( REAL = tmp1 )
    !IF(par_rank .EQ. 0) PRINT *, 'aux_vec_fluc inlet sum: ', tmp1

    !DO i=1,dim
    !  IF(par_rank .EQ. 0) PRINT *, 'dim = ', i 
    !  CALL print_extrema(aux_vec_fluc(1:nlocal,i),nlocal, 'aux_vec_fluc ')
    !END DO

    !CALL parallel_global_sum( REAL = tmp2 )
    !IF(par_rank .EQ. 0) PRINT *, 'amp_modes_sum inlet sum: ', tmp2

    !CALL print_extrema(amp_modes_sum(1:nlocal),nlocal, 'amp_modes_sum ')

  END SUBROUTINE STG_aux_vec_fluc

  SUBROUTINE length_rans(nlocal, l_e, l_eta, jlev)
    USE vector_util_mod
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: nlocal, jlev
    REAL (pr), DIMENSION(nlocal,dim) :: v
    REAL (pr), DIMENSION(dim, nlocal, dim) :: du, d2u
    REAL (pr), DIMENSION (nlocal,dim*(dim+1)/2) :: S0_ij
    REAL (pr), DIMENSION(nlocal) :: turb_k, turb_diss, temp, props, local_sutherland
    REAL (pr), DIMENSION(nlocal) :: l_e, l_eta ! l_e: engery-containing length scale; l_eta: Kolmogorov length scale
    INTEGER :: i
    INTEGER :: face_type, nloc
    INTEGER, DIMENSION(0:dim) :: i_p_face
    INTEGER, DIMENSION(dim) :: face
    INTEGER, DIMENSION(nwlt) :: iloc

    INTEGER :: wlt_type, j, k, j_df, imin, i_bnd

    LOGICAL, SAVE :: header_flag = .TRUE.
    REAL (pr), ALLOCATABLE, DIMENSION(:,:), SAVE :: bnd_profileNUTB, bnd_profileuv, bnd_profileTKE
    INTEGER, SAVE :: n_profile = 0
    REAL (pr), SAVE :: R1=0.0_pr, R2=0.0_pr

    REAL (pr) :: tmp1, tmp2, floor

    floor = 1.0e-12

    IF (header_flag) THEN
      IF (stg_ransmodel == compressible_SA) THEN
        CALL bnd_coords_input(R1, R2, n_profile, bnd_profileNUTB,'profiles_RANS_nu_t')
        CALL bnd_coords_input(R1, R2, n_profile, bnd_profileuv,'profiles_RANS_uv')
      ELSE IF (stg_ransmodel == compressible_KOMET) THEN
        CALL bnd_coords_input(R1, R2, n_profile, bnd_profileNUTB,'profiles_RANS_nu_t')
        CALL bnd_coords_input(R1, R2, n_profile, bnd_profileTKE,'profiles_RANS_tke')
      END IF
      header_flag = .FALSE.
    END IF
    
    IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
      temp(:) = calc_pressure(u(:,1:n_integrated), nlocal, n_integrated ) / u(:,n_den) / R_in(Nspec) 
      local_sutherland(:) = calc_nondim_sutherland_visc( temp(:), nlocal, sutherland_const )
    END IF

    props(:) = mu_in(Nspec)  
    turb_k(:) = 0.0_pr
    turb_diss(:) = 0.0_pr
    l_e(:) = 0.0_pr
    l_eta(:) = 0.0_pr
       !DO j = 1, jlev
       !   i_p_face(0) = 1
       !   DO i=1,dim
       !      i_p_face(i) = i_p_face(i-1)*3
       !   END DO
       !   DO face_type = 0, 3**dim - 1
       !      face = INT(MOD(face_type,i_p_face(1:dim))/i_p_face(0:dim-1))-1
       !      IF( face(1) == -1 .AND. ABS(face(2)) /= 1 ) THEN  !inflow except corner points
       !         DO wlt_type = MIN(j-1,1),2**dim-1
       !            DO j_df = j, jlev
       !               DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
       DO j = 1, jlev
          DO wlt_type = MIN(j-1,1),2**dim-1
                DO face_type = 0, 3**dim - 1
                   DO j_df = j, jlev
                      DO k = 1, indx_DB(j_df,wlt_type,face_type,j)%length
                         i_bnd = indx_DB(j_df,wlt_type,face_type,j)%p(k)%i

                           IF(BL_type == 0) THEN
                             IF(distw_t(i_bnd) .LE. R2) THEN
                               IF (stg_ransmodel .EQ. compressible_SA) THEN
                               imin = MINLOC(ABS(distw_t(i_bnd) - bnd_profileNUTB(1:n_profile,1)), DIM = 1)
                               tmp1 = interpolate_bnd_coords(imin, n_profile, bnd_profileNUTB, distw_t(i_bnd)) !nu_tb: eddy viscosity
                               tmp2 = interpolate_bnd_coords(imin, n_profile, bnd_profileuv, distw_t(i_bnd)) !u'v' = - nu_tb*dydU: turbulent shear stress
                               ELSE IF (stg_ransmodel .EQ. compressible_KOMET) THEN
                               imin = MINLOC(ABS(distw_t(i_bnd) - bnd_profileNUTB(1:n_profile,1)), DIM = 1)
                               tmp1 = interpolate_bnd_coords(imin, n_profile, bnd_profileNUTB, distw_t(i_bnd)) !nu_tb: eddy viscosity
                               tmp2 = interpolate_bnd_coords(imin, n_profile, bnd_profileTKE, distw_t(i_bnd)) !turbulent kinetic energy
                               END IF
                             ELSE
                               IF (stg_ransmodel .EQ. compressible_SA) THEN
                               tmp1 = bnd_profileNUTB(n_profile,2)
                               tmp2 = bnd_profileuv(n_profile,2)
                               ELSE IF (stg_ransmodel .EQ. compressible_KOMET) THEN
                               tmp1 = bnd_profileNUTB(n_profile,2)
                               tmp2 = bnd_profileTKE(n_profile,2)
                               END IF
                             END IF
                           ELSE IF(BL_type == 1) THEN
                               IF (stg_ransmodel .EQ. compressible_SA) THEN
                               imin = MINLOC(ABS(u(i_bnd,n_map(2)) - bnd_profileNUTB(1:n_profile,1)), DIM = 1)
                               tmp1 = interpolate_bnd_coords(imin, n_profile, bnd_profileNUTB, u(i_bnd,n_map(2))) !nu_tb: eddy viscosity
                               tmp2 = interpolate_bnd_coords(imin, n_profile, bnd_profileuv, u(i_bnd,n_map(2))) !u'v' = - nu_tb*dydU: turbulent shear stress
                               ELSE IF (stg_ransmodel .EQ. compressible_KOMET) THEN
                               imin = MINLOC(ABS(u(i_bnd,n_map(2)) - bnd_profileNUTB(1:n_profile,1)), DIM = 1)
                               tmp1 = interpolate_bnd_coords(imin, n_profile, bnd_profileNUTB, u(i_bnd,n_map(2))) !nu_tb: eddy viscosity
                               tmp2 = interpolate_bnd_coords(imin, n_profile, bnd_profileTKE, u(i_bnd,n_map(2))) !turbulent kinetic energy
                               END IF
                           END IF !BL_type

                             IF (stg_ransmodel .EQ. compressible_SA) THEN
                               !turb_k(i_bnd) = -tmp2/0.3_pr !-u'v'/0.3 = nu_tb*|S|/0.3 = nu_tb*dydU/0.3
                               !turb_diss(i_bnd) = tmp2**2/tmp1 ! nu_tb*|S|**2 = (nu_tb*|S|)**2/nu_tb
                               turb_k(i_bnd) = ABS(tmp2)/0.3_pr !-u'v'/0.3 = nu_tb*|S|/0.3 = nu_tb*dydU/0.3
                               turb_diss(i_bnd) = tmp2**2/MAX(floor, tmp1) ! nu_tb*|S|**2 = (nu_tb*|S|)**2/nu_tb
                             ELSE IF (stg_ransmodel .EQ. compressible_KOMET) THEN
                               turb_k(i_bnd) = tmp2
                               turb_diss(i_bnd) = 0.09*tmp2**2/MAX(floor, tmp1) ! 0.09*k**2/nu_t
                             END IF

                               l_e(i_bnd) = MIN(2.0_pr*distw_t(i_bnd),3.0_pr*turb_k(i_bnd)**1.5_pr/(turb_diss(i_bnd)+floor))

                           IF(BL_type == 0) THEN
                             !modify l_e for the S-A model formulation
                             IF (stg_ransmodel .EQ. compressible_SA) THEN
                               IF (distw_t(i_bnd) .GE. 0.95_pr*delta99 .AND. distw_t(i_bnd) .LE. 1.05_pr*delta99) THEN
                                 l_e(i_bnd) = MAX(l_e(i_bnd)*(1.05_pr*delta99-distw_t(i_bnd))/(1.05_pr*delta99-0.95_pr*delta99)+ 0.1_pr*delta99*(distw_t(i_bnd)-0.95_pr*delta99)/(1.05_pr*delta99-0.95_pr*delta99), 0.1_pr*delta99)
                               ELSE IF (distw_t(i_bnd) .GE. 1.05_pr*delta99) THEN
                                 l_e(i_bnd) = 0.1_pr*delta99
                               END IF
                             END IF
                           END IF

                               IF ( viscmodel .EQ. viscmodel_sutherland ) THEN
                                  props(i_bnd) = props(i_bnd) * local_sutherland(i_bnd)
                               END IF
                               l_eta(i_bnd) = ((props(i_bnd)/u(i_bnd,n_den))**3/(turb_diss(i_bnd)+floor))**0.25_pr

                      END DO
                   END DO
                END DO
          END DO
       END DO
       !               END DO
       !            END DO
       !         END DO
       !      END IF
       !   END DO
       !END DO 
    


  END SUBROUTINE length_rans

  SUBROUTINE length_cut(nlocal, l_cut)
    USE wlt_trns_util_mod
    USE curvilinear
    IMPLICIT NONE

    INTEGER, INTENT(IN) :: nlocal
    REAL (pr), DIMENSION(nlocal) :: l_cut
    REAL (pr), DIMENSION(1:nlocal,1:dim) :: h_phys
    REAL (pr), DIMENSION(dim,nlocal) :: h_arr
    REAL (pr), DIMENSION(1:nlocal) :: h_max

    INTEGER:: i

    CALL get_all_local_h (h_arr)

    IF ( ANY( transform_dir(1:dim) .EQ. 1 ) ) THEN

      DO i = 1, dim
      h_phys (:, i) = h_arr(i, :) / SQRT( SUM(curvilinear_jacobian(i,1:dim,:)**2, DIM=1 ) )
      END DO

    ELSE 
      h_phys (:, 1:dim) = h_arr(1:dim, :) 
    END IF !transform_dir

    h_max(:) = MAXVAL(h_phys(:,1:dim), DIM=2)

    DO i = 1,nlocal
      l_cut(i) = 2.0_pr * MIN( MAX(h_phys(i,2), h_phys(i,dim), 0.3_pr*h_max(i)) + 0.1*distw_t(i), h_max(i) )
    END DO
  END SUBROUTINE length_cut

  SUBROUTINE set_wave_numbers(kn, ke_min)
    IMPLICIT NONE
    REAL (pr), INTENT (IN) :: ke_min
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: kn
    
    INTEGER:: i
    REAL (pr) :: k_min

    k_min = beta_stg * ke_min
    IF(ALLOCATED(kn)) DEALLOCATE(kn)
    ALLOCATE(kn(n_modes))
    DO i = 1,n_modes 
      kn(i) = k_min * (1.0_pr + alpha_stg)**(i-1)
    END DO
     
  END SUBROUTINE set_wave_numbers

  SUBROUTINE random_mode_vector( mode_vector, seed_input )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: seed_input
    REAL (pr), ALLOCATABLE, DIMENSION(:,:) :: mode_vector
    REAL (pr) :: theta, phi

    INTEGER :: iseedsize
    INTEGER, ALLOCATABLE, DIMENSION(:) :: seed

    INTEGER :: imodes, idim

    IF(ALLOCATED(mode_vector)) DEALLOCATE(mode_vector)
    ALLOCATE(mode_vector(n_modes,dim))

    CALL RANDOM_SEED(SIZE=iseedsize)  
    
    ALLOCATE(seed(iseedsize))
    seed(:) = seed_input 
    CALL RANDOM_SEED(PUT=seed)
    DEALLOCATE(seed)

       
    DO imodes = 1,n_modes
      ! generate random unit vector uniformly distributed over a sphere
      IF( par_rank .EQ. 0 ) THEN 
        CALL RANDOM_NUMBER(theta)
        CALL RANDOM_NUMBER(phi)
        theta = 2.0_pr * pi * theta
        phi = ACOS(1.0_pr - 2.0_pr * phi)
        mode_vector(imodes,1) = SIN(phi) * COS(theta)
        mode_vector(imodes,2) = SIN(phi) * SIN(theta)
        mode_vector(imodes,3) = COS(phi)
      ELSE
        mode_vector(imodes,1:dim)=0.0_pr
      END IF  
      CALL parallel_vector_sum( REAL=mode_vector(imodes,1:dim), LENGTH=dim)
    END DO

  END SUBROUTINE random_mode_vector

  SUBROUTINE random_mode_scalar( mode_scalar, seed_input )
    IMPLICIT NONE
    INTEGER, INTENT (IN) :: seed_input
    REAL (pr), ALLOCATABLE, DIMENSION(:) :: mode_scalar

    INTEGER :: iseedsize
    INTEGER, ALLOCATABLE, DIMENSION(:) :: seed

    INTEGER :: imodes, idim

    IF(ALLOCATED(mode_scalar)) DEALLOCATE(mode_scalar)
    ALLOCATE(mode_scalar(n_modes))

    CALL RANDOM_SEED(SIZE=iseedsize)  
    
    ALLOCATE(seed(iseedsize))
    seed(:) = seed_input 
    CALL RANDOM_SEED(PUT=seed)
    DEALLOCATE(seed)

       
    DO imodes = 1,n_modes
      ! generate random scalar
      IF( par_rank .EQ. 0 ) THEN 
        CALL RANDOM_NUMBER(mode_scalar(imodes))
      ELSE
        mode_scalar(imodes)=0.0_pr
      END IF  
      CALL parallel_global_sum( REAL=mode_scalar(imodes))
    END DO

  END SUBROUTINE random_mode_scalar

END MODULE synthetic_turb_generator

!-------------------------------------------------------!
! define whether to use C or Fortran style node pointer !
#ifdef TREE_NODE_POINTER_STYLE_C
#undef TREE_NODE_POINTER_STYLE_C
#endif
#ifdef TREE_NODE_POINTER_STYLE_F
#undef TREE_NODE_POINTER_STYLE_F
#endif
! define whether to use C or Fortran style node pointer !
!-------------------------------------------------------!

