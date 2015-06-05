!> module for random numbers generation
!! used for Data Assimilation purpose
!! It is mandatory to call init_normal_rand to initialize the module before using it
!! One may call finilize_normal_rand to finilize the module
!! The method used here consists in a quasi inversion of the CDF. The space is subdivided into small intervals. Given a uniform random value between 0 and 1, the CDF of the normal distribution is inverted at the value. When the inversion falls into an interval, the middle of the interval is considered as the associated normal random value.
!<
MODULE randmod
  USE general_constant
IMPLICIT NONE
	!> default number of possible values at the right of the mean
	INTEGER, PARAMETER :: DEFAULT_NRIGHT = 1024
  !> user type to store parameter of random Gaussian number generator
  TYPE, PRIVATE :: gaussian_param
    LOGICAL :: l_init = .FALSE. !> Says if the module is initialized or not
    LOGICAL :: l_stat = .FALSE. !> Save statistics for analysis? Statistics are used to check the Gaussianity of a set of generated numbers
    INTEGER :: i_nCall  = 0     !> number of call to the generator, used for statistics
    INTEGER :: i_nright = 0     !> Number of Number of possible values (greater than the mean) that can be generated
    INTEGER :: i_lb, i_ub       !> bounds of the statistics array
    REAL(KIND=cp) :: r_radius   !> Distance from the mean to the maximum/minimum number that can be generated
    REAL(KIND=cp) :: r_mean     !> mean of the distribution
    REAL(KIND=cp) :: r_sigma    !> Standard deviation of the distribution
    REAL(KIND=cp) :: r_step     !> step between possible successive values
    REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: ra_rands!>Vector of possible values
    REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: ra_cdf  !> CDF at possibles values
    !for statistics
    REAL(KIND=cp), DIMENSION(:), ALLOCATABLE :: ra_pdf  !> PDF
    INTEGER, DIMENSION(:), ALLOCATABLE :: ia_stats !> statistics, to check
  END TYPE gaussian_param

  TYPE(gaussian_param) :: tm_gaussp !> parameter for the Gaussian generator

  INTERFACE search_pos_inc
    MODULE PROCEDURE search_inc_int
    MODULE PROCEDURE search_inc_dp_real
  END INTERFACE search_pos_inc

  INTERFACE search_pos_dec
    !MODULE PROCEDURE search_inc_int
    MODULE PROCEDURE search_dec_dp_real
  END INTERFACE search_pos_dec
  
CONTAINS
  !> \brief Search the position of an integer value in an ordered 1D array using dichotomial search
  !! \param[in] ida_vec input vector in which the search is performed
  !! \param[in] id_val value to search
  !! the array is supposed to be sorted in increasing order
  !! The position of the largest element inferior or equal to val is returned; if the searched value is less than the smallest element of the array 1 is returned
  !<
  FUNCTION search_inc_int(id_val, ida_vec, id_ntry )RESULT(il_pos)
    INTEGER, DIMENSION(:), INTENT(IN) :: ida_vec
    INTEGER, INTENT(IN) :: id_val
    INTEGER, OPTIONAL, INTENT(OUT) :: id_ntry
    INTEGER :: il_pos, il_left, il_right, il_mid, il_ntry

    il_ntry = 0
    il_left = 1
    il_right = SIZE(ida_vec)
    DO WHILE(il_left<il_right)
      il_mid = (il_left + il_right + 1)/2
      IF( id_val < ida_vec(il_mid) ) THEN
        il_right = il_mid-1
      ELSE
        il_left = il_mid
      END IF
      il_ntry = il_ntry + 1
    END DO
    il_pos = il_left
    IF ( PRESENT(id_ntry) ) id_ntry = il_ntry
  END FUNCTION search_inc_int
  
  !> \brief Search the position of a value in an ordered 1D array using dichotomial search (Double precision version)
  !! \param[in] rda_vec input vector in which the search is performed
  !! \param[in] rd_val value to search
  !! the array is supposed to be sorted in increasing order
  !! The position of the largest element inferior or equal to val is returned; if the searched value is less than the smallest element of the array 1 is returned
  !<
  FUNCTION search_inc_dp_real(rd_val, rda_vec, id_ntry )RESULT(il_pos)
    REAL(KIND=cp), DIMENSION(:), INTENT(IN) :: rda_vec
    REAL(KIND=cp), INTENT(IN) :: rd_val
    INTEGER, OPTIONAL, INTENT(OUT) :: id_ntry
    INTEGER :: il_pos, il_left, il_right, il_mid, il_ntry

    il_ntry = 0
    il_left = 1
    il_right = SIZE(rda_vec)
    DO WHILE(il_left<il_right)
      il_mid = (il_left + il_right + 1)/2
      IF( rd_val < rda_vec(il_mid) ) THEN
        il_right = il_mid-1
      ELSE
        il_left = il_mid
      END IF
      il_ntry = il_ntry + 1
    END DO
    il_pos = il_left
    IF ( PRESENT(id_ntry) ) id_ntry = il_ntry
  END FUNCTION search_inc_dp_real

  !> \brief Search the position of a value in an ordered 1D array using dichotomial search
  !! \param[in] rda_vec input vector in which the search is performed
  !! \param[in] rd_val value to search
  !! the array is supposed to be sorted in decreasing order
  !! The position of the largest element superior or equal to val is returned; if the searched value is less than the smallest element of the array, SIZE(array) is returned
  !<
  FUNCTION search_dec_dp_real(rd_val, rda_vec, id_ntry )RESULT(il_pos)
    REAL(KIND=cp), DIMENSION(:), INTENT(IN) :: rda_vec
    REAL(KIND=cp), INTENT(IN) :: rd_val
    INTEGER, OPTIONAL, INTENT(OUT) :: id_ntry
    INTEGER :: il_pos, il_left, il_right, il_mid, il_ntry

    il_ntry = 0
    il_left = 1
    il_right = SIZE(rda_vec)
    DO WHILE(il_left<il_right)
      il_mid = (il_left + il_right + 1)/2
      IF( rd_val > rda_vec(il_mid) ) THEN
        il_right = il_mid-1
      ELSE
        il_left = il_mid
      END IF
      il_ntry = il_ntry + 1
    END DO
    il_pos = il_left
    IF ( PRESENT(id_ntry) ) id_ntry = il_ntry
  END FUNCTION search_dec_dp_real

  !> \brief Generate a gaussian random number of preset standard deviation and mean
  !!
  !<
  SUBROUTINE normal_rand(rd_rand)
    REAL(KIND=cp), INTENT(OUT) :: rd_rand
    REAL(KIND=cp) :: rl_cdf, rl_sign
    INTEGER :: il_pos, il_ntry

    IF(.NOT.tm_gaussp%l_init)THEN
			WRITE(*,*) "In normal_rand: randmod is not initialized, call init_normal_rand"
			CALL ABORT()
    END IF
    
    CALL RANDOM_NUMBER(rl_cdf)
    il_pos = search_pos_inc(rl_cdf, tm_gaussp%ra_cdf, il_ntry) + tm_gaussp%i_lb - 1
    !WRITE(*,FMT="(A,ES13.5E2,A,I5,A,I5,A)")"Find ", rl_cdf, " At ", il_pos, " with ", il_ntry, " tries"
    rd_rand = tm_gaussp%ra_rands(il_pos)
    IF(tm_gaussp%l_stat)THEN
      tm_gaussp%i_nCall = tm_gaussp%i_nCall + 1
      tm_gaussp%ia_stats(il_pos) = tm_gaussp%ia_stats(il_pos) + 1!for stats
    END IF
  END SUBROUTINE normal_rand

  !> \brief Initialized the Gaussian generator
  !! \param[in] mu mean of the distribution
  !! \param[in] sigma Standard deviation of the distribution
  !! \param[in] radius Distance from the mean to the maximum/minimum number that can be generated, default is set to 4*rd_sigma
  !! \param[in] nright Number of possible values greater than the mean, default is set to 127
  !! \param[in] stat says if it is necessary to save statistics
  !! \details the total number of possible values that can be generated is 2*id_nright + 1
  !<
  SUBROUTINE init_normal_rand(mu, sigma, radius, nright, stat)
    REAL(KIND=cp), OPTIONAL, INTENT(IN) :: mu, sigma
    REAL(KIND=cp), OPTIONAL, INTENT(IN) :: radius
    INTEGER, OPTIONAL, INTENT(IN) :: nright
    LOGICAL, OPTIONAL, INTENT(IN) :: stat
    REAL(KIND=cp) :: rl_hstep
    INTEGER :: ibi

    IF ( PRESENT(mu) ) THEN
      tm_gaussp%r_mean  = mu
    ELSE
      tm_gaussp%r_mean = 0.0_cp
    END IF
    IF ( PRESENT(sigma) ) THEN
      tm_gaussp%r_sigma = sigma
    ELSE
      tm_gaussp%r_sigma = 1.0_cp
    END IF
    IF( PRESENT(radius) ) THEN
      tm_gaussp%r_radius = radius
    ELSE
      tm_gaussp%r_radius = 4.0_cp*tm_gaussp%r_sigma
    END IF
    IF( PRESENT(nright) ) THEN
      tm_gaussp%i_nright = nright
    ELSE
      tm_gaussp%i_nright = DEFAULT_NRIGHT
    END IF
    IF( PRESENT(stat) ) THEN
      tm_gaussp%l_stat = stat
    ELSE
      tm_gaussp%l_stat = .FALSE.
    END IF
    tm_gaussp%i_lb = -tm_gaussp%i_nright
    tm_gaussp%i_ub =  tm_gaussp%i_nright-1
    IF( ALLOCATED(tm_gaussp%ra_rands) )DEALLOCATE(tm_gaussp%ra_rands)
    IF( ALLOCATED(tm_gaussp%ra_cdf  ) )DEALLOCATE(tm_gaussp%ra_cdf  )
    !stats
    IF(tm_gaussp%l_stat)THEN
      tm_gaussp%i_nCall = 0
      IF( ALLOCATED(tm_gaussp%ra_pdf) )DEALLOCATE(tm_gaussp%ra_pdf)
      IF( ALLOCATED(tm_gaussp%ia_stats) )DEALLOCATE(tm_gaussp%ia_stats)
      ALLOCATE(tm_gaussp%ra_pdf(tm_gaussp%i_lb:tm_gaussp%i_ub),&
               tm_gaussp%ia_stats(tm_gaussp%i_lb:tm_gaussp%i_ub) &
      )
    END IF
    ALLOCATE( tm_gaussp%ra_rands(tm_gaussp%i_lb:tm_gaussp%i_ub),&
              tm_gaussp%ra_cdf  (tm_gaussp%i_lb:tm_gaussp%i_ub) &
    )
    tm_gaussp%r_step = tm_gaussp%r_radius/(tm_gaussp%i_nright-0.5_cp)
    rl_hstep= tm_gaussp%r_step/2.0_cp
    DO ibi = tm_gaussp%i_lb,tm_gaussp%i_ub
      tm_gaussp%ra_rands(ibi) = (ibi)*tm_gaussp%r_step + tm_gaussp%r_mean
      tm_gaussp%ra_cdf(ibi)   = normal_cdf( tm_gaussp%ra_rands(ibi)-rl_hstep, tm_gaussp%r_mean, tm_gaussp%r_sigma)
      !stats
      IF(tm_gaussp%l_stat)THEN
        tm_gaussp%ia_stats(ibi) = 0
        tm_gaussp%ra_pdf(ibi) = normal_pdf( tm_gaussp%ra_rands(ibi), tm_gaussp%r_mean, tm_gaussp%r_sigma )
      END IF
    END DO
    CALL init_random_seed()
    tm_gaussp%l_init = .TRUE.
  END SUBROUTINE init_normal_rand

  !> return statistics of the random module
  !! \param[out] ssize, size of the statistic vector
  !! \param[out] x vector of abcissa of the statistic points
  !! \param[out] y vector of estimated pdf based on calls to ramdom_normal since the last call to init_normal_rand
  !! \param[out] pdf vector of true pdf
  !! \param[out] stat call stat, return 0 if OK, -1 if statistics are not saved (call to init_normal_rand with stat = .FALSE., default)
  !! \detail this routine return usefull information to check the gaussianity of the seauence of number generated since the last call to init_normal_rand
  !! \this routine should be called only if init_normal_rand has been called with stat = .TRUE.
  !<
  SUBROUTINE get_normal_stat(ssize, x, y, pdf, stat)
    INTEGER, INTENT(OUT), OPTIONAL :: ssize, stat
    REAL(KIND=cp), DIMENSION(:), INTENT(OUT), OPTIONAL :: x, y, pdf
    INTEGER :: ibi

    IF( PRESENT(ssize) ) ssize = SIZE(tm_gaussp%ia_stats)
    IF(tm_gaussp%l_stat)THEN
      IF( PRESENT(x) ) x = tm_gaussp%ra_rands
      IF( PRESENT(y) )THEN
        !the count of values in a small interval is assumed to be the aproximation (rectangle methods) of the probability of a random values to be in this interval,
        y = ( REAL(tm_gaussp%ia_stats, cp)/REAL(tm_gaussp%i_nCall,cp) )/(tm_gaussp%r_step)
      END IF
      IF( PRESENT(pdf) ) pdf = tm_gaussp%ra_pdf
      IF( PRESENT(stat) ) stat = 0
    ELSE
      IF( PRESENT(stat) ) stat = -1
    END IF
  END SUBROUTINE get_normal_stat

  SUBROUTINE finilize_normal_rand()
    !TYPE(dyn_rVector), DIMENSION(3) :: tla_save
    IF(tm_gaussp%i_nright>0)THEN
			tm_gaussp%i_nright = 0
			tm_gaussp%i_nCall  = 0
      !save statistics
      IF(tm_gaussp%l_stat)THEN
!         tla_save(1) = tm_gaussp%ra_xstat
!         tla_save(2) = tm_gaussp%ra_pdf
!         tla_save(3) = ( REAL(tm_gaussp%ia_stats, cp)/REAL(tm_gaussp%i_nCall,cp) )/(tm_gaussp%r_step)
!         CALL save_trj( tla_save, "runtime_normal_rand_stat", ld_column = .TRUE. )
!         CALL reset_drv_array( tla_save )
        DEALLOCATE(tm_gaussp%ra_pdf, tm_gaussp%ia_stats )
      END IF
      !end of saving statistics
      DEALLOCATE( tm_gaussp%ra_rands, tm_gaussp%ra_cdf )
    END IF
    tm_gaussp%l_init = .FALSE.
  END SUBROUTINE finilize_normal_rand

  !> \brief Calculate the normal probability density function at point x
  !! \param[in] rd_x point where the PDF is calculated
  !! \param[in] mu (optional, default 0) mean of the distribution
  !! \param[in] sigma (optional, default 1) standard deviation of the distribution
  !<
  FUNCTION normal_pdf(rd_x, mu, sigma) RESULT(rl_pdf)
    REAL(KIND=cp), INTENT(IN) :: rd_x
    REAL(KIND=cp), INTENT(IN), OPTIONAL :: mu, sigma
    REAL(KIND=cp) :: rl_pdf, rl_mu, rl_sigma

    IF ( PRESENT(mu) ) THEN
      rl_mu = mu
    ELSE
      rl_mu = 0.0
    END IF
    IF ( PRESENT(sigma) ) THEN
      rl_sigma = sigma
    ELSE
      rl_sigma = 1.0
    END IF

    rl_pdf = ( 1/( rl_sigma*SQRT(2*rp_pi) ) )*exp(-(rd_x-rl_mu)**2/(2.0*rl_sigma**2) )
  END FUNCTION normal_pdf

  !> \brief Calculate the normal Cumulative distribution function at point x
  !! \param[in] rd_x point where the CDF is calculated
  !! \param[in] mu (optional, default 0) mean of the distribution
  !! \param[in] sigma (optional, default 1) standard deviation of the distribution
  !<
  FUNCTION normal_cdf(rd_x, mu, sigma) RESULT(rl_cdf)
    REAL(KIND=cp), INTENT(IN) :: rd_x
    REAL(KIND=cp), INTENT(IN), OPTIONAL :: mu, sigma
    REAL(KIND=cp) :: rl_cdf, rl_mu, rl_sigma

    IF ( PRESENT(mu) ) THEN
      rl_mu = mu
    ELSE
      rl_mu = 0.0
    END IF
    IF ( PRESENT(sigma) ) THEN
      rl_sigma = sigma
    ELSE
      rl_sigma = 1.0
    END IF
    
    rl_cdf = 0.5*( 1 + erf( (rd_x-rl_mu)/(rl_sigma*SQRT(2.0)) ) )
  END FUNCTION normal_cdf

  !>random seed initialization
  SUBROUTINE init_random_seed(id_fact)
		INTEGER, OPTIONAL, INTENT(IN) :: id_fact
    INTEGER :: i, n, clock, il_fact
    REAL(KIND=cp) :: rl_rand
    INTEGER, DIMENSION(:), ALLOCATABLE :: seed

		IF( PRESENT(id_fact) )THEN
			il_fact = id_fact
		ELSE
			il_fact = 23
		END IF
    CALL RANDOM_SEED(size = n)
    ALLOCATE(seed(n))

    CALL SYSTEM_CLOCK(COUNT=clock)
		CALL RANDOM_NUMBER(rl_rand)
    seed = clock + INT(100000*rl_rand) * (/ (i - 1, i = 1, n) /)
    CALL RANDOM_SEED(PUT = seed)

    DEALLOCATE(seed)
  END SUBROUTINE init_random_seed
  
END MODULE randmod