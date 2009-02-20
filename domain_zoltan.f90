!
! Zoltan library based domain decomposition module
!
MODULE zoltan_domain_decomposition
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: zoltan_domain_decomp

CONTAINS
  
  SUBROUTINE zoltan_domain_decomp( dim_loc, Number_Vertices, Mxyz_Vertices, nproc, &
       Number_Vertices_OnEachProcess, Nwlt_Vertices, N_Update_Predict, &
       Global_Processor_Flag )
    USE precision
    IMPLICIT NONE
    INTEGER, INTENT(IN) ::  &
         dim_loc, &                                 ! problem geometric dimension
         Number_Vertices, &                         ! total number of vertices
         Mxyz_Vertices(dim_loc), &                  ! number of vertices in each direction
         nproc, &                                   ! total number of processors
         Number_Vertices_OnEachProcess(nproc), &    ! number of vertices on each processor
         Nwlt_Vertices(Number_Vertices), &          ! nwlt per vertex
         N_Update_Predict                           ! max of n_predict/n_update
    INTEGER, INTENT(OUT) :: &
         Global_Processor_Flag(Number_Vertices)     ! output partition
    
    INTEGER, PARAMETER :: Partitioning_Method = 1   ! 1-Geometric, 2-Graph, 3-HyperGraph
    INTEGER :: i, j, i_t, &
         Number_Vertices_Neighbors(Number_Vertices), &       ! number of neighbours for each vertice
         Vertices_Global_ID(Number_Vertices), &              ! ID starting from 1 of all vertices in the order or processor rank
         Edges_Vertices_ID(Number_Vertices*2*dim_loc), &     ! ID of neighbours for each vertice
         i_p_face(0:dim_loc), &
         i_p(0:dim_loc), &
         face(dim_loc), &
         ixyz(dim_loc), &
         ixyz_t(dim_loc), &
         num_of_ones, num, &
         n_pr(Number_Vertices), n_up(Number_Vertices)
         
    REAL(pr) :: Vertices_Coordinates(Number_Vertices*dim_loc)
    REAL(pr), PARAMETER :: EdgeWeight_Global_SafetyFactor = 0.1_pr

    
    
    ! n_predict/update arrays
    n_pr = N_Update_Predict
    n_up = N_Update_Predict
    

    ! set Vertices_Global_ID(:)
    DO i=1,Number_Vertices
       Vertices_Global_ID(i)=i	          
    END DO


    ! for a regular grid
    ! set Number_Vertices_Neighbors(:), Edges_Vertices_ID(:),
    ! and Vertices_Coordinates(:)
    ! e.g.
    !       7-----8-----9
    !       |     |     |         Number_Vertices_Neighbors = (/2,3,2, 3,4,3, 2,3,2/)
    !       4-----5-----6   ==>   Edges_Vertices_ID(:) =(/2,4, 1,5,3, 2,6, 1,5,7, 2,4,8,6, .../)
    !       |     |     |
    !       1-----2-----3
    i_p_face(0) = 1
    i_p(0) = 1
    DO i=1,dim_loc
       i_p_face(i) = i_p_face(i-1)*3
       i_p(i) = i_p(i-1)*Mxyz_Vertices(i)
    END DO
    num_of_ones = 1                ! running index in Edges_Vertices_ID(:)
    num = 1                        ! running index in Vertices_Coordinates(:)
    Number_Vertices_Neighbors = 0
    Edges_Vertices_ID = 0
    Vertices_Coordinates = 0.0_pr

    DO i=1,Number_Vertices
       ixyz(1:dim_loc) = INT(MOD(i-1,i_p(1:dim_loc))/i_p(0:dim_loc-1))
!!$       ! in case we do not need Edges_Vertices_ID(:)
!!$       face = -1 + INT((ixyz(1:dim_loc)+1)/Mxyz_Vertices(1:dim_loc)) &
!!$            + MIN(1,MOD(ixyz(1:dim_loc),Mxyz_Vertices(1:dim_loc)))
!!$       num_of_ones = SUM(ABS(face(1:dim_loc)))
!!$       Number_Vertices_Neighbors(i) = dim_loc*2 - num_of_ones
       DO j=1,dim_loc
          ixyz_t = ixyz
          ixyz_t(j) = ixyz_t(j) + 1
          IF (ixyz_t(j).LT.Mxyz_Vertices(j)) THEN
             i_t = 1+SUM(ixyz_t(1:dim_loc)*i_p(0:dim_loc-1))
             Number_Vertices_Neighbors(i) = Number_Vertices_Neighbors(i) + 1
             Edges_Vertices_ID(num_of_ones) = Vertices_Global_ID(i_t)
             num_of_ones = num_of_ones + 1
          END IF
          ixyz_t(j) = ixyz_t(j) - 2
          IF (ixyz_t(j).GE.0) THEN
             i_t = 1+SUM(ixyz_t(1:dim_loc)*i_p(0:dim_loc-1))
             Number_Vertices_Neighbors(i) = Number_Vertices_Neighbors(i) + 1
             Edges_Vertices_ID(num_of_ones) = Vertices_Global_ID(i_t)
             num_of_ones = num_of_ones + 1
          END IF
          Vertices_Coordinates(num) = 1.0_pr*ixyz(j)
          num = num + 1
       END DO
    END DO
    

    
    
    
    
    
    CALL ZOLTAN_DOMAIN_PARTITIONING ( &
         Number_Vertices, &
         Number_Vertices_Neighbors, &
         Number_Vertices_OnEachProcess, &
         Vertices_Global_ID, &
         Edges_Vertices_ID, &
         Nwlt_Vertices, &
         N_Update_Predict, &
         N_Update_Predict, &
         dim_loc, &
         Vertices_Coordinates, &
         Partitioning_Method, &
         EdgeWeight_Global_SafetyFactor, &
         Global_Processor_Flag &
         )
    


  END SUBROUTINE zoltan_domain_decomp

END MODULE zoltan_domain_decomposition
