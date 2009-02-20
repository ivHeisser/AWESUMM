#ifndef ZOLTAN_PARTITIONING__HEADER_H
#define ZOLTAN_PARTITIONING__HEADER_H


// uppend underscore or set lowercase if necessary
#include "lowercase.h"


// Zoltan interface function for FORTRAN
extern "C" int ZOLTAN_DOMAIN_PARTITIONING
(
 int           *FromFortran__Number_Vertices,                 // IN [total number of vertices on all the proessors]
 int           *FromFortran__Number_Vertices_Neighbors,       // IN [number of neighbours for each vertex]
 int           *FromFortran__Number_Vertices_OnEachProcess,   //[number of vertices on each processor]
 int           *FromFortran__Vertices_Global_ID,              //[ID starting from 1 of all vertices in the order or processor rank]
 int           *FromFortran__Edges_Vertices_ID,               //[ID of neighbours for each vertex]
 int           *FromFortran__nwlt_Vertices,                   //[nwlt per vertex] 
 int           *FromFortran__N_Predict,                       //[n_prdct]
 int           *FromFortran__N_Update,                        //[n_updt]
 int           *FromFortran__Problem_Dimension,               //[dim]
 double        *FromFortran__Vertices_Coordinates,            //[]
 int           *FromFortran__Partitioning_Method,             //[]
 double         *FromFortran__EdgeWeight_Global_SafetyFactor,  //[]
 int           *FromFortran__Global_Processor_Flag            //[]
 );


extern int           Number_Vertices;
extern int          *Number_Vertices_Neighbors;
extern int          *Number_Vertices_OnEachProcess;
extern int          *Vertices_Global_ID;
extern int          *Edges_Vertices_ID;
extern int          *nwlt_Vertices;
extern int          *N_Predict;
extern int          *N_Update;
extern int           Problem_Dimension;
extern double       *Vertices_Coordinates;
//extern std::string   Partitioning_Method;
//extern static        char          Partitioning_Method[20];
extern int           Partitioning_Method;
extern double         EdgeWeight_Global_SafetyFactor;
extern int          *Global_Processor_Flag;


extern int           verbosity;



extern int myRank;
extern int numProcs;



static int argc;
static char **argv;





#endif
