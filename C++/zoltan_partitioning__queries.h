#ifndef ZOLTAN_PARTITIONING__QUERIES_H
#define ZOLTAN_PARTITIONING__QUERIES_H

/******************************************************************************
**                                                                           **
**                    Application Defined Query Functions                    **
**                                                                           **
**                                    f o r                                  **
**                                                                           **
** Interface Function Between  wlt3D code  and  Zoltan Partitioning Lirary   **
**                                                                           **
**                                                                           **
**    Zoltan :: Copyright (c) 2000-2008, Sandia National Laboratories.       **
**                                                                           **
*******************************************************************************/


#include "zoltan_cpp.h"
#include "zoltan_partitioning__header.h"
#include "math.h"












///// * * * * *         G e n e r a l     Q u e r i e s         * * * * * /////


/* 
 **************************************************************
 * Prototype: ZOLTAN_NUM_OBJ_FN
 *
 * Return the number of objects I own.  
 *
 * Zoltan partitions a collection of objects distributed
 * across processes. In this example objects are vertices, and 
 * they are dealt out like cards based on process rank.
 **************************************************************
 */
static int Get_Number_of_Objects(void  *data, 
                                 int   *ierr)
{
  int NumObject;
  

  NumObject = Number_Vertices_OnEachProcess[myRank];   //Number_Vertices;

  //printf(" myRank : %d                  I am Here !!!!   Inside    Get_Number_of_Objects(...)      my NumObject :: %d    \n",myRank,NumObject);

  *ierr = ZOLTAN_OK;

  return NumObject;
}





/* 
 **************************************************************
 * Prototype: ZOLTAN_OBJ_LIST_FN
 *
 * Return list of my objects, with optional object weights.  
 *
 * Zoltan requires that objects be identified with an application
 * global ID.  The ID for a single object can be an integer array 
 * of arbitrary length.  Each process can optionally provide a
 * local ID for each object.  In this case, Zoltan will provide
 * the local ID in addition to the application global ID when 
 * querying the process.  If the application indicated that it 
 * will be supplying object weights, the application provides
 * those as well with this query function.
 **************************************************************
 */
static void Get_Object_List(void           *data, 
                            int            sizeGID,
                            int            sizeLID,
                            ZOLTAN_ID_PTR  globalID,
                            ZOLTAN_ID_PTR  localID,
                            int            wgt_dim,
                            float          *obj_wgts, 
                            int            *ierr)
{
int i, shift; //j, k, next;


  /* By setting parameters, I previously gave the Zoltan library 
   * the length of my global IDs, local IDs, and object weights.
   */

  if (sizeGID != 1){  /* My global IDs are 1 integer */
    *ierr = ZOLTAN_FATAL;
    return;
  }


  for (i=0, shift=0; i<myRank; i++)
	  shift += Number_Vertices_OnEachProcess[i];

				
  for (i=0; i<Number_Vertices_OnEachProcess[myRank]; i++) {
	  globalID[i]  =  Vertices_Global_ID[shift+i];
	  localID[i]   =  i;
	  obj_wgts[i]  =  (float)nwlt_Vertices[shift+i]; //Weight_Vertices[k];

	  //printf(" myRank : %d                  I am Here !!!!   Inside    Get_Object_List(...)      my globalID[%d] :: %d    \n",myRank,i,globalID[i]);
	  //printf(" myRank : %d                  I am Here !!!!   Inside    Get_Object_List(...)      my localID[%d]  :: %d    \n",myRank,i,localID[i]);
	  //printf(" myRank : %d                  I am Here !!!!   Inside    Get_Object_List(...)      my obj_wgts[%d] :: %d    \n",myRank,i,obj_wgts[i]);
  }

  

  *ierr = ZOLTAN_OK;

  return;
}





/* 
 **************************************************************
 * Prototype: ZOLTAN_OBJ_LIST_FN
 *
 * Return list of my objects.
 * This version assumes we are not supplying object local IDs or
 * object weights.  We may use it for the HyperGraph method.
 * 
 * For HyperGraph methods.
 **************************************************************
 */
static void Get_HG_Object_List(void           *data, 
                               int            sizeGID,
                               int            sizeLID,
                               ZOLTAN_ID_PTR  globalID,
                               ZOLTAN_ID_PTR  localID,
                               int            wgt_dim,
                               float          *obj_wgts, 
                               int            *ierr)
{
int i, shift; 



  if (sizeGID != 1){                                                 /* my Global IDs  are 1 integer */
    *ierr = ZOLTAN_FATAL;
    return;
  }


  for (i=0, shift=0; i<myRank; i++)
	  shift += Number_Vertices_OnEachProcess[i];

				
  for (i=0; i<Number_Vertices_OnEachProcess[myRank]; i++) {
	  globalID[i]  =  Vertices_Global_ID[shift+i];
  }

  

  *ierr = ZOLTAN_OK;

  return;
}
















///// * * * * *      H y p e r G r a p h     M e t h o d s      * * * * * /////

static struct _hg_data{
                       int  numEdges;
                       int  numPins;
}hg_data;


/* 
 **************************************************************
 * Prototype: ZOLTAN_HG_SIZE_CS_FN
 *
 * This function tells the Zoltan library how many hyperedges
 * I will supply, and how many total pins (vertices) are in those
 * hyperedges, and my choice of compressed hyperedge format.
 *
 * For HyperGraph methods.
 *
 * We will create a hypergraph out of the simple graph in the
 * following way.  For every vertex in the graph, we will 
 * create a hyperedge connecting that vertex and each of its
 * neighbors. (So for each vertex, we will have as many as
 * hyperedge as number of its neighbors.
 *
 * We will supply this hypergraph to Zoltan in compressed
 * hyperedge format.  (Compressed vertices is other choice.  See
 * the Zoltan User's Guide section on this query function for
 * more information on compressed formats.)
 *
 * We will initially divide the hyperedges across the processes
 * in a round robin manner.  However Zoltan does not require 
 * that each process supply an entire hyperedge.  Hyperedges 
 * could be distributed across processes. 
 **************************************************************
 */
void Get_HG_Size(void  *data,
				 int   *num_lists,
				 int   *num_pins, 
                 int   *format,
				 int   *ierr)
{
int    i, shift;
struct _hg_data   *hgd;

  hgd = (struct _hg_data *)data;

  hgd->numEdges = 0;
  hgd->numPins  = 0;



  for (i=0, shift=0; i<myRank; i++)
	  shift += Number_Vertices_OnEachProcess[i];


  for (i=0; i<Number_Vertices_OnEachProcess[myRank]; i++) {
	  hgd->numPins   += 2 * Number_Vertices_Neighbors[shift+i];      /* Counting  Pins of my HyperEdge */
	  hgd->numEdges  +=     Number_Vertices_Neighbors[shift+i];      /* Counting  my HyperEdge */        
  }


  //printf(" myRank : %d                  I am Here !!!!   Inside    Get_HG_Size(...)      numPins :: %05d          numEdges :: %05d    \n",myRank,hgd->numPins,hgd->numEdges);

  


  *num_lists = hgd->numEdges;
  *num_pins  = hgd->numPins;
  *format    = ZOLTAN_COMPRESSED_EDGE;  
  *ierr      = ZOLTAN_OK;

  return;
}
/* 





/* 
 **************************************************************
 * Prototype: ZOLTAN_HG_CS_FN
 *
 * Return a compressed list describing the hypergraph sparse matrix.
 * We can think of the columns as vertices and the rows as
 * hyperedges.  For each row we have ones in the column representing
 * vertices in the hyperedge, and zeroes in the other entries.
 * 
 * For HyperGraph methods.
 **************************************************************
 */
void Get_HG(void           *data,
			int            sizeGID,
			int            num_rows,
			int            num_pins, 
            int            format,
			ZOLTAN_ID_PTR  edge_GID,
			int            *edge_ptr, 
            ZOLTAN_ID_PTR  pin_GID,
			int            *ierr) 
{
int               i, j, shift, npins;
struct _hg_data   *hgd;


  hgd    = (struct _hg_data *)data;

  if ((num_rows != hgd->numEdges) || (num_pins != hgd->numPins) ||
      (format != ZOLTAN_COMPRESSED_EDGE)){
    *ierr = ZOLTAN_FATAL;
    return;
  }



  npins = 0;


  for (i=0, shift=0; i<myRank; i++)
	  shift += Number_Vertices_OnEachProcess[i];


  int  EV_ID=0;
  for (i=0; i<shift; i++)
       EV_ID += Number_Vertices_Neighbors[i];
  
  
  int HGE_GID = EV_ID;


  for (i=0; i<Number_Vertices_OnEachProcess[myRank]; i++) {
           
      /* list global ID of each pin (vertex) in hyperedge */
      for (j=0; j<Number_Vertices_Neighbors[shift+i]; j++){

		  *edge_ptr++  =  npins;                                     /* index into start of Pin list */      
		  *edge_GID++  =  HGE_GID;                                   /* HyperEdge Global ID */        
		  *pin_GID++   =  Edges_Vertices_ID[EV_ID];                  /* HyperEdge Pins   Global ID */        
		  *pin_GID++   =  Vertices_Global_ID[shift+i];               /* HyperEdge Pins   Global ID */      
		   npins      +=  2;                                         /* Counting  Pins of my HyperEdge */
		   HGE_GID++;
		   EV_ID++;
      }
  }



  *ierr = ZOLTAN_OK;

  return;
}





/* 
 **************************************************************
 * Prototype: ZOLTAN_HG_SIZE_EDGE_WTS_FN
 *
 * This query function returns the number of hyperedges for which
 * the process will supply edge weights.  The edges for which
 * a process supplies edge weights need not be the same edges
 * for which it supplied pins.  Multiple processes can supply
 * weights for the same edge.  The multiple weights are resolved
 * according the the setting of the PGH_EDGE_WEIGHT_OPERATION 
 * parameter.  Edge weights are optional.
 *
 * For HyperGraph methods.
 **************************************************************
 */
void Get_HG_Num_Edge_Weights(void  *data, 
							 int   *num_edges,
							 int   *ierr) 
{
struct _hg_data *hgd;

  hgd    = (struct _hg_data *)data;


  *num_edges = hgd->numEdges;
  *ierr = ZOLTAN_OK;

  return;
}





/* 
 **************************************************************
 * Prototype: ZOLTAN_HG_EDGE_WTS_FN
 *
 * This query function supplies edge weights to the
 * Zoltan library.  The edge global ID corresponds to the
 * hyperedge global IDs supplied in the ZOLTAN_HG_CS_FN.
 * The edge local IDs are for consistency with the rest
 * of the Zoltan library, but at this point in time, there
 * is no interface that uses local IDs to refer to hyperedges.
 *
 * The edge weight dimension was supplied by the application 
 * as the value of the EDGE_WEIGHT_DIM parameter.  If the dimension 
 * is greater than one, list all weights for the first edge,
 * followed by all weights for the second edge, and so on.
 *
 * For HyperGraph methods.
 **************************************************************
 */
void Get_HyperEdge_Weights(void           *data,
						   int            sizeGID,          
						   int            sizeLID, 
						   int            num_edges, 
						   int            edge_weight_dim,          
						   ZOLTAN_ID_PTR  edge_GID, 
						   ZOLTAN_ID_PTR  edge_LID,          
						   float          *edge_weight, 
						   int            *ierr) 
{
int              i, j, shift;
int              max_N= 0 ;
struct _hg_data  *hgd;


  hgd    = (struct _hg_data *)data;


  if ((sizeGID != 1) || (sizeLID != 0) || 
      (num_edges != hgd->numEdges) || (edge_weight_dim != 1)){
    *ierr = ZOLTAN_FATAL;
    return;
  }


  for (i=0, shift=0; i<myRank; i++)
	  shift += Number_Vertices_OnEachProcess[i];


  int  EV_ID=0;
  for (i=0; i<shift; i++)
       EV_ID += Number_Vertices_Neighbors[i];
  
  
  int HGE_GID = EV_ID;


  if  ( N_Predict > N_Update ) 
    max_N = N_Predict;
  else 
    max_N = N_Update;

  for (i=0; i<Number_Vertices_OnEachProcess[myRank]; i++) {
    for (j=0; j<Number_Vertices_Neighbors[shift+i]; j++){

      *edge_GID++    =  HGE_GID;                                 /* HyperEdge Global ID */        

      *edge_weight++ =  (float)(pow(nwlt_Vertices[shift+i],(Problem_Dimension-1)/(1.0*Problem_Dimension)) * max_N)
	* EdgeWeight_Global_SafetyFactor;    /* HyperEdge Weight    */
      
      HGE_GID++;
    }
  }
  
  
  
  *ierr = ZOLTAN_OK;
  return;
}












///// * * * * *       G e o m e t r i c     M e t h o d s       * * * * * /////


/* 
 **************************************************************
 * Prototype: ZOLTAN_NUM_GEOM_FN
 *
 * Return the dimension of a vertex
 * 
 * For Geometric methods.
 **************************************************************
 */
static int Get_Num_Geometry(void  *data,
                            int   *ierr)
{
  *ierr = ZOLTAN_OK;

  //printf(" myRank : %d                  I am Here !!!!   Inside    Get_Num_Geometry(...)      my Problem_Dimension :: %d    \n",myRank,Problem_Dimension);


  return Problem_Dimension;
}
/* 





/* 
 **************************************************************
 * Prototype: ZOLTAN_GEOM_MULTI_FN
 *
 * Return the coordinates of my objects (vertices), for
 * 
 * For Geometric methods.
 **************************************************************
 */
static void Get_Geometry_List(void           *data,
							  int            sizeGID,
							  int            sizeLID,
                              int            num_obj,
                              ZOLTAN_ID_PTR  globalID,
							  ZOLTAN_ID_PTR  localID,
                              int            num_dim,
							  double         *geom_vec,
							  int            *ierr)
{
int i, j;


  if ( (sizeGID != 1) || (sizeLID != 1) || (num_dim != 2)){
    *ierr = ZOLTAN_FATAL;
    return;
  }

  for (i=0;  i < num_obj ; i++){
    for (j=0; j<Problem_Dimension; j++)
		geom_vec[Problem_Dimension*i + j]     = (double)Vertices_Coordinates[Problem_Dimension*i + j];

	//if (verbosity == 1){
		//if ( Problem_Dimension == 2 )	
			//printf(" Rank : %d of %d      Local ID %d of %d my Total Objects        X : %f        Y : %f    \n",
			       //myRank, numProcs, i, num_obj, geom_vec[Problem_Dimension*i], geom_vec[Problem_Dimension*i+1]);
		//else if ( Problem_Dimension == 3 )	
			//printf(" Rank : %d of %d      Local ID %d of %d my Total Objects        X : %f        Y : %f          Z : %f    \n",
			       //myRank, numProcs, i, num_obj, geom_vec[Problem_Dimension*i], geom_vec[Problem_Dimension*i+1], geom_vec[Problem_Dimension*i+2]);
	//}
  }


  *ierr = ZOLTAN_OK;
  return;
}


















///// * * * * *           G r a p h     M e t h o d s           * * * * * /////


/* 
 **************************************************************
 * Prototype: ZOLTAN_NUM_EDGES_MULTI_FN
 *
 * Return the number of edges for each vertex in the ID lists.
 * 
 * For Graph methods.
 **************************************************************
 */
static void get_num_edges_list(void           *data,
							   int            sizeGID, 
							   int            sizeLID,
                               int            num_obj,
                               ZOLTAN_ID_PTR  globalID, 
							   ZOLTAN_ID_PTR  localID,
                               int            *numEdges, 
							   int            *ierr)
{
int i, idx;


  if ( (sizeGID != 1) || (sizeLID != 1)){
    *ierr = ZOLTAN_FATAL;
    return;
  }




  *ierr = ZOLTAN_OK;
  return;
}





/* 
 **************************************************************
 * Prototype: ZOLTAN_EDGE_LIST_MULTI_FN
 *
 * For every vertex in the ID list, return a list of all its
 * adjacent vertices, and the processes on which they reside.
 * Also include the edge weights if any.
 * 
 * For Graph methods.  
 **************************************************************
 */
static void get_edge_list(void *data,
						  int            sizeGID,
						  int            sizeLID,
                          int            num_obj, 
						  ZOLTAN_ID_PTR  globalID, 
						  ZOLTAN_ID_PTR  localID,
                          int            *num_edges, 
                          ZOLTAN_ID_PTR  nborGID, 
						  int            *nborProc,
                          int            wgt_dim, 
						  float          *ewgts, 
						  int            *ierr)
{
int             i, j, idx;
ZOLTAN_ID_PTR   nextID; 
int             *nextProc;


  if ( (sizeGID != 1) || (sizeLID != 1) ||
       (wgt_dim != 0)){                                              /* Not using Edge Weights */
    *ierr = ZOLTAN_FATAL;
    return;
  }

  
  nextID = nborGID;
  nextProc = nborProc;



  *ierr = ZOLTAN_OK;

  return;
}



#endif
