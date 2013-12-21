!#define MPI_INIT MPI_INIT_
!#define MPI_COMM_SIZE MPI_COMM_SIZE_
!#define MPI_COMM_RANK MPI_COMM_RANK_
!#define MPI_FINALIZE MPI_FINALIZE_
!#define MPI_ALLTOALL MPI_ALLTOALL_
!#define MPI_ALLTOALLV MPI_ALLTOALLV_
!#define MPI_ALLREDUCE MPI_ALLREDUCE_
!#define MPI_ALLGATHER MPI_ALLGATHER_
!#define MPI_ALLGATHERV MPI_ALLGATHERV_



      PROGRAM Fortran_Calls_C

      include 'mpif.h'         ! FORTRAN77 include file 
      !use mpi                 ! FORTRAN90 



!/*
! *   A very simple mesh or graph.
! *   Global IDs of vertices are 1 through 25.
! *   Vertex adjacencies are listed in the "E_V_ID" array.
! *
! *   Regarded as a mesh, vertex 1 is at location (0,0)
! *   and vertex 25 is at location (4,4);
! *
! *  21----22----23----24---25
! *  |     |     |     |    |
! *  16----17----18----19---20
! *  |     |     |     |    |
! *  11----12----13----14---15
! *  |     |     |     |    |
! *  6-----7-----8-----9----10
! *  |     |     |     |    |
! *  1-----2-----3-----4----5
! *
! */




      INTEGER, PARAMETER :: pr = KIND (1.0d0)




!  /******************************************************************
!  ** L o c a l     V a r i a b l e s     for     main(...)
!  ******************************************************************/
      INTEGER myRank, numProcs, ierror, tag, status(MPI_STATUS_SIZE)

      INTEGER  i, j, next, EVID__Data_Count
      INTEGER  row, col




	  INTEGER  P_Dim 
      INTEGER  NumVertices
      INTEGER  P_M     !// 1 Geometric   OR   3 HyperGraph   OR   2 Graph  ::  Currently Geometric is working only.
      REAL     EW_G_SF


      INTEGER   N_V_OEP(10)     !  malloc( sizeof(int) * (numProcs+2) );   // Why 2 ?    Just to be safe!  Actually 1 is enough.             
      INTEGER   V_G_ID(30)      !  malloc( sizeof(int) * (NumVertices+2) );      
      INTEGER   N_P(30)         !  malloc( sizeof(int) * (NumVertices+2) );      
      INTEGER   N_U(30)         !  malloc( sizeof(int) * (NumVertices+2) );      
      INTEGER   G_P_F(30)       !  malloc( sizeof(int) * (NumVertices+2) );      
      !doubleprecision    V_C(100)    !  malloc( sizeof(double) * (NumVertices*P_Dim+2) );
      REAL (pr) :: V_C(100)    ! 0.0_pr
!      REAL (pr), dimension (50) :: V_C=(/ &
!      0.0_pr, 0.0_pr, &
!      1.0_pr, 0.0_pr, &
!      2.0_pr, 0.0_pr, &
!      3.0_pr, 0.0_pr, &
!      4.0_pr, 0.0_pr, &
!      0.0_pr, 1.0_pr, &
!      1.0_pr, 1.0_pr, &
!      2.0_pr, 1.0_pr, &
!      3.0_pr, 1.0_pr, &
!      4.0_pr, 1.0_pr, &
!      0.0_pr, 2.0_pr, &
!      1.0_pr, 2.0_pr, &
!      2.0_pr, 2.0_pr, &
!      3.0_pr, 2.0_pr, &
!      4.0_pr, 2.0_pr, &
!      0.0_pr, 3.0_pr, &
!      1.0_pr, 3.0_pr, &
!      2.0_pr, 3.0_pr, &
!      3.0_pr, 3.0_pr, &
!      4.0_pr, 3.0_pr, &
!      0.0_pr, 4.0_pr, &
!      1.0_pr, 4.0_pr, &
!      2.0_pr, 4.0_pr, &
!      3.0_pr, 4.0_pr, &
!      4.0_pr, 4.0_pr &
!      /)
      
      
      
      
      INTEGER  nwlt_V(30) 

      INTEGER, dimension (25) :: N_V_N = (/2, 3, 3, 3, 2, 3, 4, 4, 4, 3, 3, 4, 4, 4, 3, 3, 4, 4, 4, 3, 2, 3, 3, 3, 2/)

      INTEGER, dimension (100) :: E_V_ID=(/ &
      2,6, &      
      1,3,7, &    
      2,8,4, &
      3,9,5, &
      4,10, &
      1,7,11, &
      6,2,8,12, &
      7,3,9,13, &
      8,4,10,14, &
      9,5,15, &
      6,12,16, &
      11,7,13,17, &
      12,8,14,18, &
      13,9,15,19, &
      14,10,20, &
      11,17,21, &
      16,12,18,22, &
      17,13,19,23, &
      18,14,20,24, &
      19,15,25, &
      16,22, &
      21,17,23, &
      22,18,24, &
      23,19,25, &
      24,20 &
      , 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 &      
      /)










!  /******************************************************************
!  ** Initialize MPI 
!  ******************************************************************/
      
      CALL MPI_Init_(ierror)   
      CALL MPI_Comm_size_(MPI_COMM_WORLD, numProcs, ierror)   
      CALL MPI_Comm_rank_(MPI_COMM_WORLD, myRank, ierror)   

      print*, 'my Rank', myRank, ' :   Fortran_calls__Zoltan_C_Interface.f90'   
      CALL MPI_Barrier_(MPI_COMM_WORLD, ierror)











      P_M = 1                        !// 1 Geometric   OR   3 HyperGraph   OR   2 Graph  ::  Currently Geometric is working only.

	  P_Dim = 2                      !// Problem Geometric Dimension
	  
      NumVertices = 25
      
      EW_G_SF = 0.1
      
      





      EVID__Data_Count = 0
      DO i=1,NumVertices
         EVID__Data_Count = EVID__Data_Count + N_V_N(i)
      END DO


    

!      //*******    DYNAMICALLY ALLOCATED ARRAYS    ********//
!         int          *N_V_OEP, *V_G_ID, *E_V_ID ;
!         double       *V_C;
!		 float        *nwlt_V;

!		 /*  C + +   
!         N_V_OEP      =  new  int[numProcs+2];              
!         V_G_ID       =  new  int[NumVertices+2];         !// Why 2 ?    Just to be safe!  Actually 1 is enough.
!         nwlt_V       =  new  int[NumVertices+2];
!         E_V_ID       =  new  int[EVID__Data_Count+2];
!         V_C          =  new  long double[NumVertices*P_Dim+2];
!		 */   
!         N_V_OEP      =  malloc( sizeof(int) * (numProcs+2) );              
!         V_G_ID       =  malloc( sizeof(int) * (NumVertices+2) );         !// Why 2 ?    Just to be safe!  Actually 1 is enough.
!         E_V_ID       =  malloc( sizeof(int) * (EVID__Data_Count+2) );
!         V_C          =  malloc( sizeof(double) * (NumVertices*P_Dim+2) );
!         nwlt_V       =  malloc( sizeof(float)  * (NumVertices+2) );

!         //memset( N_V_OEP,    0, (numProcs+2)*sizeof(int));
!         //memset( V_G_ID,     0, (NumVertices+2)*sizeof(int));
!         //memset( nwlt_V,     0, (NumVertices+2)*sizeof(int));
!         //memset( E_V_ID,     0, (EVID__Data_Count+2)*sizeof(int));
!         //memset( V_C,        0, (NumVertices*P_Dim+2)*sizeof(long double));
!      //***************************************************//







      N_V_OEP(1)=10
      N_V_OEP(2)=15
      

      
	  DO i=1,NumVertices
	     V_G_ID(i)=i	          
	  END DO



      DO i=1,NumVertices 
         nwlt_V(i) = 10*(i-1)+5 ! real( 10*(i-1)+5 )           
      END DO
      
      

      DO i=1,NumVertices 
         N_P(i) = 3           ! N_Predict for all vertices (Trees) is   3
         N_U(i) = 3           ! N_Update  for all vertices (Trees) is   3           
      END DO




  


      DO i=1,NumVertices
         row = (V_G_ID(i) - 1) / 5
         col = (V_G_ID(i) - 1) - row*5

         !col = (V_G_ID(i) - 1) % 5;

		 V_C(P_Dim*(i-1)+1)  = real(col, pr)  ! ???????? real*8(col)         (double)col;   !//printf("V_C[P_Dim*i] : %f        ",V_C[P_Dim*i]); 
         V_C(P_Dim*(i-1)+2)  = real(row, pr)  ! ???????? real*8(row)         (double)row;   !//printf("V_C[P_Dim*i+1] : %f\n",      V_C[P_Dim*i+1]);
         
         !print*, 'my Rank', myRank, '  X  :: ', V_C(P_Dim*i), '  Y  :: ', V_C(P_Dim*i+1)
         !print*, 'my Rank', myRank, '[',i,']','  Y  :: ', V_C(P_Dim*(i-1)+2)
         
      END DO










    CALL Trilinos_Interface ( &
         NumVertices, &  ! Number_Vertices, &                   ! total number of vertices on all the proessors
         P_Dim )
  







      DO j=0,numProcs
         CALL MPI_Barrier_(MPI_COMM_WORLD, ierror)
         IF ( myRank == j ) THEN
            DO i=1,NumVertices 
               print*, 'my Rank', myRank, '[',i,']', '  Global Processor Flag  :: ', G_P_F(i)
            END DO
         END IF
      END DO



!	if (N_V_OEP) free(N_V_OEP);
!	if (V_G_ID) free(V_G_ID);
!	if (nwlt_V) free(nwlt_V);
!	if (E_V_ID) free(E_V_ID);
!	if (V_C) free(V_C);



	  !MPI_Finalize();
      CALL MPI_Finalize_(ierror)



     
      
      
      END

