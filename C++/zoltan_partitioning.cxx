
/******************************************************************************
**                                                                           **
** Interface Function Between  wlt3D code  and  Zoltan Partitioning Lirary   **
**                                                                           **
**                                                                           **
**    Zoltan :: Copyright (c) 2000-2008, Sandia National Laboratories.       **
**                                                                           **
*******************************************************************************/


#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "zoltan_cpp.h"

#include "zoltan_partitioning__header.h"
#include "zoltan_partitioning__queries.h"





                        
int           Number_Vertices;
int          *Number_Vertices_Neighbors;
int          *Number_Vertices_OnEachProcess;
int          *Vertices_Global_ID;
int          *Edges_Vertices_ID;
int          *nwlt_Vertices;
int          *N_Predict;
int          *N_Update;
int           Problem_Dimension;
double       *Vertices_Coordinates;
int           Partitioning_Method;
double         EdgeWeight_Global_SafetyFactor;
int          *Global_Processor_Flag;

int           verbosity=1;



int myRank;
int numProcs;





/* c + +
int Domain_Partitioning(
                       int           FromFortran__Number_Vertices,
                       int           FromFortran__Number_Vertices_Neighbors[],
                       int           FromFortran__Number_Vertices_OnEachProcess[],
                       int           FromFortran__Vertices_Global_ID[], 
                       int           FromFortran__Edges_Vertices_ID[],
                       int           FromFortran__nwlt_Vertices[],
                       int           FromFortran__N_Predict[],
                       int           FromFortran__N_Update[],
                       int           FromFortran__Problem_Dimension,
					   double        FromFortran__Vertices_Coordinates[],
                       //char          Partitioning_Method[])
                       //std::string   Partitioning_Method)
                       int           FromFortran__Partitioning_Method)
					   */



int ZOLTAN_DOMAIN_PARTITIONING(
                       int           *FromFortran__Number_Vertices,
                       int           *FromFortran__Number_Vertices_Neighbors,       //[]
                       int           *FromFortran__Number_Vertices_OnEachProcess,   //[]
                       int           *FromFortran__Vertices_Global_ID,              //[]
                       int           *FromFortran__Edges_Vertices_ID,               //[]
                       int           *FromFortran__nwlt_Vertices,                   //[] 
                       int           *FromFortran__N_Predict,                       //[] 
                       int           *FromFortran__N_Update,                        //[] 
                       int           *FromFortran__Problem_Dimension,
                       double        *FromFortran__Vertices_Coordinates,            //[]
                       int           *FromFortran__Partitioning_Method,
                       double         *FromFortran__EdgeWeight_Global_SafetyFactor,
                       int           *FromFortran__Global_Processor_Flag)           //[]

{





  /*************************************************************************
  ** L o c a l     V a r i a b l e s     for     Domain_Partitioning(...)
  **************************************************************************/
  int              rc, i, ngids, nextIdx;
  
  float            ver;
  
  struct           Zoltan_Struct *zz;
  
  int              changes, numGidEntries, numLidEntries, numImport, numExport;

  ZOLTAN_ID_PTR    importGlobalGids, importLocalGids;
  ZOLTAN_ID_PTR    exportGlobalGids, exportLocalGids;
  
  int              *importProcs, *importToPart, *exportProcs, *exportToPart;
  int              *gid_flags, *gid_list;








  /******************************************************************
  ** MPI   ::    Getting Processors Rank   and   Total Number
  ******************************************************************/
  
  // NO Need to Initialize the MPI, it has already been done in Fortran
  MPI_Comm_rank(MPI_COMM_WORLD, &myRank);
  MPI_Comm_size(MPI_COMM_WORLD, &numProcs);





  /******************************************************************
  ** A s s i g n i n g     G l o b a l     V a r i a b l e s 
  ******************************************************************/
 
  Number_Vertices                =  *FromFortran__Number_Vertices;
  Problem_Dimension              =  *FromFortran__Problem_Dimension;
  Partitioning_Method            =  *FromFortran__Partitioning_Method;
  EdgeWeight_Global_SafetyFactor =  *FromFortran__EdgeWeight_Global_SafetyFactor;
 


  /******************************************************************
  ** A s s i g n i n g     G l o b a l     A r r a y s 
  ******************************************************************/

  Number_Vertices_Neighbors      =   FromFortran__Number_Vertices_Neighbors;       
  Number_Vertices_OnEachProcess  =   FromFortran__Number_Vertices_OnEachProcess;   
  Vertices_Global_ID             =   FromFortran__Vertices_Global_ID;              
  Edges_Vertices_ID              =   FromFortran__Edges_Vertices_ID;               
  nwlt_Vertices                  =   FromFortran__nwlt_Vertices;                   
  Vertices_Coordinates           =   FromFortran__Vertices_Coordinates;           
  N_Predict                      =   FromFortran__N_Predict;
  N_Update                       =   FromFortran__N_Update;
  Global_Processor_Flag          =   FromFortran__Global_Processor_Flag;





  int  EVID__Data_Count=0;
  for (i=0; i<Number_Vertices; i++)
       EVID__Data_Count += FromFortran__Number_Vertices_Neighbors[i];
  //printf("myRank %d            EVID__Data_Count  %d \n\n\n", myRank, EVID__Data_Count);


      //*******    DYNAMICALLY ALLOCATED ARRAYS    ********//
         //Number_Vertices_Neighbors          =  malloc( sizeof(int) * (Number_Vertices+2) );             
         //Number_Vertices_OnEachProcess      =  malloc( sizeof(int) * (numProcs+2) );              
         //Vertices_Global_ID                 =  malloc( sizeof(int) * (Number_Vertices+2) );         // Why 2 ?    Just to be safe!  Actually 1 is enough.
         //Edges_Vertices_ID                  =  malloc( sizeof(int) * (EVID__Data_Count+2) );
         //nwlt_Vertices                      =  malloc( sizeof(int) * (Number_Vertices+2) );
         //Vertices_Coordinates               =  malloc( sizeof(double) * (Number_Vertices*Problem_Dimension+2) );
      //***************************************************//


      
  //for (i=0; i<Number_Vertices; i++)                      Number_Vertices_Neighbors[i]      =  FromFortran__Number_Vertices_Neighbors[i];
  //for ( i=0; i<numProcs; i++)                            Number_Vertices_OnEachProcess[i]  =  FromFortran__Number_Vertices_OnEachProcess[i];
  //for (i=0; i<Number_Vertices; i++)                      Vertices_Global_ID[i]             =  FromFortran__Vertices_Global_ID[i];
  //for (i=0; i<EVID__Data_Count; i++)                     Edges_Vertices_ID[i]              =  FromFortran__Edges_Vertices_ID[i];
  //for (i=0; i<Number_Vertices; i++)                      nwlt_Vertices[i]                  =  FromFortran__nwlt_Vertices[i];
  //for (i=0; i<Number_Vertices*Problem_Dimension; i++)    Vertices_Coordinates[i]           =  FromFortran__Vertices_Coordinates[i];
  
 






  /******************************************************************
  ** Checking Passing Parameters  To    Domain_Partitioning(...)
  ******************************************************************/
  
  MPI_Barrier(MPI_COMM_WORLD);
  printf(" Rank : %d of %d         Number_Vertices :: %d       Problem_Dimension :: %d        Partitioning_Method :: %d        EdgeWeight_Global_SafetyFactor :: %f \n",
         myRank, numProcs, Number_Vertices, Problem_Dimension, Partitioning_Method, EdgeWeight_Global_SafetyFactor);
  MPI_Barrier(MPI_COMM_WORLD);
  printf("\n\n\n\n\n");
  MPI_Barrier(MPI_COMM_WORLD);
  printf("\n\n\n\n\n");



  for (i=0; i<numProcs; i++)  
	  printf(" myRank  %d                 Number_Vertices_OnEachProcess ::  %d ", myRank, Number_Vertices_OnEachProcess[i]);
  MPI_Barrier(MPI_COMM_WORLD);
  printf("\n\n\n\n\n");



  if (myRank == 0)
	  for (i=0; i<Number_Vertices; i++)
		  printf("my Rank  %d     NVN[%d] %d        X[%d]  :: %f             Y[%d]  :: %f           nwlt_Vertices[%d] %d               VGlobal_ID %d       N_Predict %d         N_Update %d\n",
		  myRank, i, Number_Vertices_Neighbors[i], i, Vertices_Coordinates[Problem_Dimension*i], i, Vertices_Coordinates[Problem_Dimension*i+1], i, nwlt_Vertices[i], Vertices_Global_ID[i], N_Predict[i], N_Update[i] );
  MPI_Barrier(MPI_COMM_WORLD);
  printf("\n\n\n\n\n");
  if (myRank == 1)
	  for (i=0; i<Number_Vertices; i++)
		  printf("my Rank  %d     NVN[%d] %d        X[%d]  :: %f             Y[%d]  :: %f           nwlt_Vertices[%d] %d               VGlobal_ID %d       N_Predict %d         N_Update %d\n",
		  myRank, i, Number_Vertices_Neighbors[i], i, Vertices_Coordinates[Problem_Dimension*i], i, Vertices_Coordinates[Problem_Dimension*i+1], i, nwlt_Vertices[i], Vertices_Global_ID[i], N_Predict[i], N_Update[i] );
  MPI_Barrier(MPI_COMM_WORLD);
  printf("\n\n\n\n\n");



  if (myRank == 0){
  int shift = 0;
  for (i=0, shift=0; i<myRank; i++)
	  shift += Number_Vertices_OnEachProcess[i];
  //shift++;

  for (i=0;  i < Number_Vertices_OnEachProcess[myRank] ; i++)
	  printf(" Rank : %d of %d      Global ID : %d        Local ID: %d of my Number_Vertices_OnEachProcess[%d]     Number_Vertices_Neighbors[%d]      X : %f      Y : %f               nwlt_Vertices[%d]\n", 
		     myRank, numProcs, Vertices_Global_ID[shift+i], i, Number_Vertices_OnEachProcess[myRank], Number_Vertices_Neighbors[shift+i], Vertices_Coordinates[Problem_Dimension*(shift+i)], Vertices_Coordinates[Problem_Dimension*(shift+i)+1],nwlt_Vertices[shift+i]);
  printf("\n\n\n\n\n\n\n\n");
 }
  MPI_Barrier(MPI_COMM_WORLD);
  if (myRank == 1){
  int shift = 0;
  for (i=0, shift=0; i<myRank; i++)
	  shift += Number_Vertices_OnEachProcess[i];
  //shift++;

  for (i=0;  i < Number_Vertices_OnEachProcess[myRank] ; i++)
	  printf(" Rank : %d of %d      Global ID : %d        Local ID: %d of my Number_Vertices_OnEachProcess[%d]     Number_Vertices_Neighbors[%d]      X : %f      Y : %f               nwlt_Vertices[%d]\n", 
		     myRank, numProcs, Vertices_Global_ID[shift+i], i, Number_Vertices_OnEachProcess[myRank], Number_Vertices_Neighbors[shift+i], Vertices_Coordinates[Problem_Dimension*(shift+i)], Vertices_Coordinates[Problem_Dimension*(shift+i)+1],nwlt_Vertices[shift+i]);
  printf("\n\n\n\n\n\n\n\n");
  }
  MPI_Barrier(MPI_COMM_WORLD);
  

	

	
	

 


  /******************************************************************
  ** Initialize Zoltan
  ******************************************************************/

  rc = Zoltan_Initialize(argc, argv, &ver);

  if (rc != ZOLTAN_OK){
      printf("sorry...\n");
      MPI_Finalize();
      exit(0);
  }
  //printf(" myRank : %d                  I am Here !!!!   After      Zoltan_Initialize(argc, argv, &ver) \n",myRank);






  /******************************************************************
  ** Create a Zoltan Library Structure 
  **                            for this instance of load balancing.
  ** 
  ** Set the Parameters  and  Query Functions 
  **                     that will govern the library's calculation.
  ** 
  ** See the Zoltan User's Guide
  **          for the definition of these and many other parameters.
  ******************************************************************/

  zz = Zoltan_Create(MPI_COMM_WORLD);
  //printf(" myRank : %d                  I am Here !!!!   After      Zoltan_Create(MPI_COMM_WORLD) \n",myRank);
 





  //If (Partitioning_Method == "HyperGraph" ){
  //If ( strcmp(Partitioning_Method,"Hypergraph") == 0 ){
  if (Partitioning_Method == 3 ) {
  
	  /* General parameters */                                // http://www.cs.sandia.gov/Zoltan/ug_html/ug_param.html#General_Parameters

      if (verbosity==1) 
      Zoltan_Set_Param(zz, "DEBUG_LEVEL",     "10");          /* Debugging Levels in Zoltan */      // The DEBUG_LEVEL parameter determines how much debugging information is printed to stdout by Zoltan  ( 0 to 10 )
      else             
      Zoltan_Set_Param(zz, "DEBUG_LEVEL",     "0");       
      Zoltan_Set_Param(zz, "LB_METHOD",       "HYPERGRAPH");  /* Partitioning Method */
      Zoltan_Set_Param(zz, "NUM_GID_ENTRIES", "1");           /* Global IDs are integers */         // The number of unsigned integers that should be used to represent a global identifier (ID). Values greater than zero are accepted.
      Zoltan_Set_Param(zz, "NUM_LID_ENTRIES", "1");           /* Local  IDs are integers */         // The number of unsigned integers that should be used to represent a local identifier (ID). Values greater than or equal to zero are accepted. 
      Zoltan_Set_Param(zz, "OBJ_WEIGHT_DIM",  "1");           /* Gives 1 weight per vertex */       // The number of weights (to be supplied by the user in a query function) associated with an object. If this parameter is zero, all objects have equal weight. Some algorithms may not support multiple (multidimensional) weights.
                                                                                                    // If  OBJ_WEIGHT_DIM=1   ADD_OBJ_WEIGHT MUST be NONE 
      Zoltan_Set_Param(zz, "RETURN_LISTS",    "ALL");         /* export AND import lists */



      /* HyperGraph parameters */                                       // http://www.cs.sandia.gov/Zoltan/ug_html/ug_alg_phg.html

      Zoltan_Set_Param(zz, "HYPERGRAPH_PACKAGE",          "PHG");       /* version of method */
      Zoltan_Set_Param(zz, "PHG_COARSENING_METHOD",       "ipm");       // Low-level parameter: The method to use in the matching/coarsening phase:                                ( AGG , IPM , L-IPM  , A-IPM )
      Zoltan_Set_Param(zz, "PHG_COARSEPARTITION_METHOD",  "greedy");    // Low-level parameter: Method to partition the coarsest (smallest) hypergraph; typically done in serial:  ( RANDOM , LINEAR , GREEDY , AUTO )
      Zoltan_Set_Param(zz, "PHG_REFINEMENT_METHOD",       "fm");        // Low-level parameter: Refinement algorithm:  ( FM , NO )
      Zoltan_Set_Param(zz, "PHG_EDGE_WEIGHT_OPERATION",   "MAX");       // Operation to be applied to edge weights supplied by different processes for the same hyperedge:         ( ADD , MAX , ERROR )
      Zoltan_Set_Param(zz, "PHG_EDGE_SIZE_THRESHOLD",     ".7");        // Low-level parameter: Value 0.0 through 1.0, if number of vertices in hyperedge divided by total vertices in hypergraph exceeds this fraction, the hyperedge will be omitted.
      Zoltan_Set_Param(zz, "ADD_OBJ_WEIGHT",              "NONE");      // Add another object (vertex) weight. Currently multi-weight partitioning is not supported, but this parameter may also be used for implicit vertex weights.   ( NONE , UNIT or VERTICES (each vertex has weight 1.0) , PINS or NONZEROS or vertex degree (vertex weight equals number of hyperedges containing it, i.e., the degree) )
                                                                        // If  OBJ_WEIGHT_DIM=1   ADD_OBJ_WEIGHT MUST be NONE 



      /* Default Values: 
                           LB_APPROACH                      =  REPARTITION
                           PHG_REPART_MULTIPLIER            =  100 
                           PHG_MULTILEVEL=1 if LB_APPROACH  =  partition or repartition; 0 otherwise. 
                           PHG_EDGE_WEIGHT_OPERATION        =  max 
                           ADD_OBJ_WEIGHT                   =  none 
                           PHG_CUT_OBJECTIVE                =  connectivity 
                           CHECK_HYPERGRAPH                 =  0
                           PHG_OUTPUT_LEVEL                 =  0 
                           PHG_COARSENING_METHOD            =  agg 
                           PHG_COARSEPARTITION_METHOD       =  auto 
                           PHG_REFINEMENT_METHOD            =  fm 
                           PHG_REFINEMENT_QUALITY           =  1 
                           PHG_RANDOMIZE_INPUT              =  0 
                           PHG_EDGE_SIZE_THRESHOLD          =  0.25 
                           PHG_PROCESSOR_REDUCTION_LIMIT    =  0.5 
                           */


      /* Query Functions - defined in wlt3D_Partitioning__Queries.h */
      // General Query Functions 
      Zoltan_Set_Num_Obj_Fn(          zz, Get_Number_of_Objects,   &hg_data);  // ZOLTAN_NUM_OBJ_FN   ::   Number of items on processor
      Zoltan_Set_Obj_List_Fn(         zz, Get_Object_List,         &hg_data);  // ZOLTAN_OBJ_LIST_FN  ::   List of item IDs and weights
      // HyperGraph Query Functions
      Zoltan_Set_HG_Size_CS_Fn(       zz, Get_HG_Size,             &hg_data);  // ZOLTAN_HG_SIZE_CS_FN        ::   Number of hyperedge pins
      Zoltan_Set_HG_CS_Fn(            zz, Get_HG,                  &hg_data);  // ZOLTAN_HG_CS_FN             ::   List of hyperedge pins
      Zoltan_Set_HG_Size_Edge_Wts_Fn( zz, Get_HG_Num_Edge_Weights, &hg_data);  // ZOLTAN_HG_SIZE_EDGE_WTS_FN  ::   Number of hyperedge weights
      Zoltan_Set_HG_Edge_Wts_Fn(      zz, Get_HyperEdge_Weights,   &hg_data);  // ZOLTAN_HG_EDGE_WTS_FN       ::   List of hyperedge weights

      //if (verbosity==1) 
          //printf(" myRank : %d                  I am Here !!!!   After      Setting   General parameters   &&   HG parameters    \n",myRank);

  }







  //If (Partitioning_Method == "Gepmetric" ){
  //If ( strcmp(Partitioning_Method,"Gepmetric") == 0 ){
  if ( Partitioning_Method == 1 ) {

      /* General parameters */
  
      if (verbosity==1) 
      Zoltan_Set_Param(zz, "DEBUG_LEVEL",     "10");          /* Debugging Levels in Zoltan */      // The DEBUG_LEVEL parameter determines how much debugging information is printed to stdout by Zoltan  ( 0 to 10 )
      else             
      Zoltan_Set_Param(zz, "DEBUG_LEVEL",     "0");       
      Zoltan_Set_Param(zz, "LB_METHOD", "RCB");
      Zoltan_Set_Param(zz, "NUM_GID_ENTRIES", "1"); 
      Zoltan_Set_Param(zz, "NUM_LID_ENTRIES", "1");
      Zoltan_Set_Param(zz, "OBJ_WEIGHT_DIM",  "1");
      Zoltan_Set_Param(zz, "RETURN_LISTS",    "ALL");



      /* RCB parameters */

      Zoltan_Set_Param(zz, "KEEP_CUTS",               "1"); 
      Zoltan_Set_Param(zz, "RCB_OUTPUT_LEVEL",        "0");
      Zoltan_Set_Param(zz, "RCB_RECTILINEAR_BLOCKS",  "1"); 
 



      /* Default Values: 
                           RCB_OVERALLOC             =  1.2
                           RCB_REUSE                 =  0
                           RCB_OUTPUT_LEVEL          =  0
                           CHECK_GEOM                =  1
                           KEEP_CUTS                 =  0
                           AVERAGE_CUTS              =  0
                           RCB_LOCK_DIRECTIONS       =  0
                           REDUCE_DIMENSIONS         =  0
                           DEGENERATE_RATIO          =  10
                           RCB_SET_DIRECTIONS        =  0
                           RCB_RECTILINEAR_BLOCKS    =  0
                           RCB_RECOMPUTE_BOX         =  0
                           OBJ_WEIGHTS_COMPARABLE    =  0
                           RCB_MULTICRITERIA_NORM    =  1
                           RCB_MAX_ASPECT_RATIO      =  10
                           */


      /* Query Functions - defined in wlt3D_Partitioning__Queries.h */
      // General Query Functions 
      Zoltan_Set_Num_Obj_Fn(          zz, Get_Number_of_Objects,   NULL);  // ZOLTAN_NUM_OBJ_FN   ::   Number of items on processor
      Zoltan_Set_Obj_List_Fn(         zz, Get_Object_List,         NULL);  // ZOLTAN_OBJ_LIST_FN  ::   List of item IDs and weights
      // Geometric Query Functions
      Zoltan_Set_Num_Geom_Fn(         zz, Get_Num_Geometry,        NULL);  // ZOLTAN_NUM_GEOM_FN  ::   Dimensionality of domain
      Zoltan_Set_Geom_Multi_Fn(       zz, Get_Geometry_List,       NULL);  // ZOLTAN_GEOM_FN      ::   Coordinates of items


      //if (verbosity==1)       
		  //printf(" myRank : %d                  I am Here !!!!   After      Setting   General parameters   &&   RCB parameters    \n",myRank);
  }








  /******************************************************************
  ** Zoltan can now partition the vertices.
  ** 
  ** Our Assumption :: 
  **                     Number of Partitions = Number of Processes.  
  ** 
  ******************************************************************/

  rc = Zoltan_LB_Partition(zz,                 /* input (all remaining fields are output) */
                           &changes,              /* 1 if partitioning was changed, 0 otherwise */ 
                           &numGidEntries,           /* Number of Integers   used for a   Global ID */
                           &numLidEntries,           /* Number of Integers   used for a   Local ID */
                           &numImport,               /* Number of vertices to be sent to me */
                           &importGlobalGids,     /* Global IDs of vertices   to be sent to   me */
                           &importLocalGids,      /* Local  IDs of vertices   to be sent to   me */
                           &importProcs,             /* Process rank   for source of   each Incoming Vertex */
                           &importToPart,            /* New Partition  for each             Incoming vertex */
                           &numExport,            /* Number of Vertices           I must send to   other Processes*/
                           &exportGlobalGids,     /* Global IDs of the vertices   I must send */
                           &exportLocalGids,      /* Local  IDs of the vertices   I must send */
                           &exportProcs,             /* Process    to which   I send each of the vertices */
                           &exportToPart);           /* Partition  to which          each        vertex  will belong */


  if (rc != ZOLTAN_OK){
    printf("sorry...\n");
    MPI_Finalize();
    Zoltan_Destroy(&zz);
    exit(0);
  }



  /******************************************************************
  ** Now, Rebalance the problem by 
  **                    Sending the objects to their new partitions. 
  ******************************************************************/
  //printf(" myRank : %d                  I am Here !!!!   After      Zoltan_LB_Partition(...)    \n",myRank);

















      //*******    DYNAMICALLY ALLOCATED ARRAYS    ********//
         //int  *Global_Processor_Flag;
               //Global_Processor_Flag  =  malloc( sizeof(int) * (Number_Vertices+2) );             
      //***************************************************//





  int   j, next, i_I, i_E, Belong_To_Export, shift;

  //int   nwlt_From_Other;

  float Total_Weight_Before = 0.0;
  float Total_Weight_After  = 0.0;
  
  //MPI_Barrier(MPI_COMM_WORLD);  
  //printf("\n\n\n\n\n");
  //MPI_Barrier(MPI_COMM_WORLD);  
  //for (i=0, next=0; i<numProcs; i++)
	  //for (j=0; j<Number_Vertices_OnEachProcess[i]; j++, next++)
		  //Global_Processor_Flag[next] = i;
	

  for (i=0; i<numProcs; i++){
	  MPI_Barrier(MPI_COMM_WORLD);
	  if (i==myRank){  

		  //printf ("i %d    myRank %d         \n", i,  myRank);
          // no  myRank  check here   but   then  loop  over all  processors   Number_Vertices_OnEachProcess[myRank]
		  //printf(" myRank %d   numImport %d\n",myRank,numImport);
		  //printf(" myRank %d   numExport %d\n",myRank,numExport);
		  //for (i_I=0; i_I<numImport; i_I++) printf(" myRank %d   importProcs %d\n",myRank,importProcs[i_I]);
		  //for (i_E=0; i_E<numExport; i_E++) printf(" myRank %d   exportProcs %d\n",myRank,exportProcs[i_E]);

		  shift = 0;
		  for (j=0, shift=0; j<myRank; j++)
			  shift += Number_Vertices_OnEachProcess[j];
		  next=shift;


	      for (j=0; j<Number_Vertices_OnEachProcess[myRank]; j++) {
	 	       Global_Processor_Flag[next] = myRank;
		       next++;		  
	      }		  
	      next=shift;


		  //printf("myRank (First): %d            ",myRank);		  
		  //for (j=0; j<Number_Vertices; j++)
			  //printf("     [%d]%d",j,Global_Processor_Flag[j]);



		  //printf("\n\n\n\nmyRank %d    Global IDs ::     ",myRank);
		  if (changes==1) {
			  for (j=0; j<Number_Vertices_OnEachProcess[myRank]; j++) {	  
				  i_E = 0;
				  Belong_To_Export = 0;
				  while ( (i_E<numExport) && (Belong_To_Export==0) ){
					  if ( Vertices_Global_ID[next] == exportGlobalGids[i_E] ){
						  Belong_To_Export = 1;
						  Global_Processor_Flag[next] = exportProcs[i_E];
					  }
					  i_E++;
				  }
				  if (Belong_To_Export==0){
					  Global_Processor_Flag[next] = myRank;
					  //printf("[%d]%d(%d)       ",next,Vertices_Global_ID[next],Global_Processor_Flag[next]);
					  //printf("%-5d       ",Vertices_Global_ID[next]);
					  //Total_Weight_After += (float)nwlt_Vertices[next];
				  }
				  //else if (Belong_To_Export==1){
					  //nwlt_From_Other = nwlt_Vertices[next];
					  //printf ("i %d    myRank %d         nwlt_From_Other %d \n", i,  myRank, nwlt_From_Other);
					  //MPI_Bcast(&nwlt_From_Other, 1, MPI_INT, i, MPI_COMM_WORLD);
					  //MPI_Send(nwlt_Vertices[next], 1, MPI_INT, exportProcs[i_E-1], tag, MPI_COMM_WORLD);
					  //MPI_Bcast(source);
                      //if (myRank==exportProcs[i_E-1]){ 
						  //MPI_Recv(&nwlt_From_Other, 1, MPI_INT, source, tag, MPI_COMM_WORLD);                      
						  //Total_Weight_After += (float)nwlt_From_Other;   // Update  Total_Weight_After  on   exportProcs[i_E-1]
					  //}
				  //}
				  next++; 
			  }
			  //for (i_I=0; i_I<numImport; i_I++){
				  //Global_Processor_Flag[importGlobalGids[i_I]-1] = importProcs[i_I];
				  //?//printf("%d(%d)       ",importGlobalGids[i_I],Global_Processor_Flag[importGlobalGids[i_I]-1]);
				  //printf("%-5d       ",importGlobalGids[i_I]);
				  //Total_Weight_After += (float)nwlt_Vertices[importGlobalGids[i_I]-1];
			  //}
		  }
		  //else if (changes==0) {
			   //for (j=0; j<Number_Vertices_OnEachProcess[myRank]; j++){
				    //printf("%-5d       ",Vertices_Global_ID[next]);		
					//Global_Processor_Flag[next] = myRank;
					//next++;
			   //}
		  //}

		  //printf("    Changes in myRank : %d            ",myRank);		  
		  //for (j=shift; j<shift+Number_Vertices_OnEachProcess[myRank]; j++)
			  //printf("     [%d]%d",j,Global_Processor_Flag[j]);

		  //MPI_Bcast(&Global_Processor_Flag[shift], Number_Vertices_OnEachProcess[myRank], MPI_INT, i, MPI_COMM_WORLD);
	  }	  
	  MPI_Bcast(&shift, 1, MPI_INT, i, MPI_COMM_WORLD);
	  MPI_Bcast(&Global_Processor_Flag[shift], Number_Vertices_OnEachProcess[i], MPI_INT, i, MPI_COMM_WORLD);
  }


  //for (i_E=0; i_E<numExport; i_E++){
	  //if ( Vertices_Global_ID[next] != exportGlobalGids[i_E] )		
		  //printf("%d       ",Vertices_Global_ID[next]);
  //}					  

/*
  int row, col;
  MPI_Barrier(MPI_COMM_WORLD);  
  printf("\n\n\n\n\n");
  MPI_Barrier(MPI_COMM_WORLD);  
  if (myRank==0){  
	  printf("\n\n\n\n\n");
	  printf(" Vertices Global ID  (Processor)\n");
	  printf(" ===============================\n");
	  for (i=0; i<Number_Vertices; i++){	      	  
		  row = i / 5;    	  
		  col = i % 5; 	  
		  //printf("row : %d       col : %d",row,col);	  
		  if (col==4)
			  printf("     %-2d(%d)\n",Vertices_Global_ID[i],Global_Processor_Flag[i]);
		  else
			  printf("     %-2d(%d)",Vertices_Global_ID[i],Global_Processor_Flag[i]);	 

	  }
  }

*/



  if (verbosity == 1){
  
	  MPI_Barrier(MPI_COMM_WORLD);    
	  printf("\n\n\n\n\n");  
	  MPI_Barrier(MPI_COMM_WORLD);    
	  for (i=0; i<numProcs; i++){
		  MPI_Barrier(MPI_COMM_WORLD);       
	      printf("\n\n");	  
		  if (i==myRank){
		      printf("[Vertices Global ID]  Processor\n");	  
		      printf("===============================\n");	  
			  printf("Printed  by  myRank :: %d          \n",myRank);		  
			  for (j=0; j<Number_Vertices; j++)
				  printf("[%d]%d     ",Vertices_Global_ID[j], Global_Processor_Flag[j]);	  
		  }  
	  }
		  


      MPI_Barrier(MPI_COMM_WORLD);
      printf("\n\n\n\n\n");
      MPI_Barrier(MPI_COMM_WORLD);
	  for (i=0; i<numProcs; i++){
		  MPI_Barrier(MPI_COMM_WORLD);
		  printf("\n\n");
	      if (i==myRank)
		      if (changes==1) {
			      printf("\n\nmyRank %d      Export  Global IDs ::     ", myRank);
			      for (i_E=0; i_E<numExport; i_E++)
				       printf("%d       ",exportGlobalGids[i_E]);
			      printf("\n\nmyRank %d      Import  Global IDs ::     ", myRank);
			      for (i_I=0; i_I<numImport; i_I++)
				       printf("%d       ",importGlobalGids[i_I]);
		      }
	  }



      MPI_Barrier(MPI_COMM_WORLD);
      printf("\n\n\n\n\n");
      MPI_Barrier(MPI_COMM_WORLD);
  
      //printf("myRank : %d              ngids : %d \n",     myRank, ngids);
      printf("myRank : %d              Changes : %d \n",   myRank, changes);      MPI_Barrier(MPI_COMM_WORLD);
      printf("myRank : %d              numImport : %d \n", myRank, numImport);    MPI_Barrier(MPI_COMM_WORLD);
      printf("myRank : %d              numExport : %d \n", myRank, numExport);    MPI_Barrier(MPI_COMM_WORLD);
  }










  MPI_Barrier(MPI_COMM_WORLD);  
  printf("\n\n\n\n\n");
  MPI_Barrier(MPI_COMM_WORLD);  
  if (myRank==0){  
	  printf("\n\n\n\n\n");
	  printf(" Weights\n");
	  printf(" =======\n");
  }


  for (i=0; i<numProcs; i++){
	  MPI_Barrier(MPI_COMM_WORLD);
	  if (i==myRank){  		  

		  shift = 0;		  
		  for (j=0, shift=0; j<myRank; j++)			  
			  shift += Number_Vertices_OnEachProcess[j];		  
		  next=shift;

		  for (j=0; j<Number_Vertices_OnEachProcess[myRank]; j++) {
			  Total_Weight_Before += (float)nwlt_Vertices[next];
			  next++;
		  }

		  for (j=0; j<Number_Vertices; j++){	 
			  if ( Global_Processor_Flag[j] == myRank )
				  Total_Weight_After += (float)nwlt_Vertices[j];
		  }

		  printf(" myRank : %d                Total_Weight_Before : %-7.2f            Total_Weight_After : %-7.2f \n",myRank,Total_Weight_Before,Total_Weight_After);

	  }
  }


  MPI_Barrier(MPI_COMM_WORLD);  
  printf("\n\n\n\n\n");





  






  /******************************************************************
  ** Free the arrays  allocated by      Zoltan_LB_Partition, and
  ** Free the storage allocated for the Zoltan structure.
  ******************************************************************/

  Zoltan_LB_Free_Part(&importGlobalGids, 
	                  &importLocalGids, 
                      &importProcs, 
					  &importToPart);
  
  Zoltan_LB_Free_Part(&exportGlobalGids, 
	                  &exportLocalGids, 
                      &exportProcs, 
					  &exportToPart);

  Zoltan_Destroy(&zz);

  /**********************
  ** all done ***********
  **********************/

  
  return 0;




  /******************************************************************
  ** Free    DYNAMICALLY ALLOCATED 
  **         G l o b a l     V a r i a b l e s  ARRAYS
  ******************************************************************/

	//if  (Number_Vertices_Neighbors)       free (Number_Vertices_Neighbors);
	//if  (Number_Vertices_OnEachProcess)   free (Number_Vertices_OnEachProcess);
	//if  (Vertices_Global_ID)              free (Vertices_Global_ID);
	//if  (Edges_Vertices_ID)               free (Edges_Vertices_ID);
	//if  (nwlt_Vertices)                   free (nwlt_Vertices);
	//if  (Vertices_Coordinates)            free (Vertices_Coordinates);
	//if  (Global_Processor_Flag)           free (Global_Processor_Flag);

}
