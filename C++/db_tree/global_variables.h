/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#ifndef DATABASE_GLOBAL_VARIABLES_H
#define DATABASE_GLOBAL_VARIABLES_H



/*-----------------------------------------------------------------------------------------*/
/*  Global_variables class                                                                 */
/*-----------------------------------------------------------------------------------------*/
class Global_variables
{
 public:
#if TREE_VERSION == 0
  int* FINEST_MESH;          // m_x * 2^{J_max-1}
  int* PERIODIC;             // periodic boundary conditions marker
  const int DIM_NUM,         // number of space dimensions (1 or more)
    LEAVES,                  // number of leaves of -1 level
    VAL_NUM,                 // number of real function values
    VAL_NUM_I,               // number of integer function values
    J_MAX,                   // max level
    J_TREE,                  // from that level trees are growing
    TYPES_NUM,               // number of types (4,8,etc)
    par_rank,                // rank of the processor
    par_size;                // total number of the processors
  
  
#elif TREE_VERSION == 1
  
#ifndef FIX_FINEST_MESH_DATABASE_TREE
  int* FINEST_MESH;            // m_x * 2^{J_max-1}
#else
  int FINEST_MESH[DIM_MAX];
#endif
  int* PERIODIC,               // periodic boundary conditions marker
    DIM_NUM,                 // number of space dimensions (1 or more)
    VAL_NUM,                 // number of real function values
    VAL_NUM_I,               // number of integer function values
    J_MAX,                   // max level
    J_TREE,                  // from that level trees are growing
    TYPES_NUM,               // number of wavelet types (4,8,etc)
    QUAD,                    // == 2**DIM_NUM
    par_rank,                // rank of the processor
    par_size;                // total number of the processors
  
#endif

  Global_variables (const int*&, const int*&,
		    const int&, const int&,
		    const int&, const int&,
		    const int&, const int&, const int&);
  ~Global_variables ();

};




#endif /* DATABASE_GLOBAL_VARIABLES_H */
