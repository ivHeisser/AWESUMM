/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/

#include "global_variables.h"


/*--------------------------------------------------------------------------------------------*/
/* Global variables                                                                           */
/*--------------------------------------------------------------------------------------------*/
Global_variables::Global_variables (const int*& m, const int*& p,
				    const int& j_tree, const int& j_max,
				    const int& val, const int& ival,
				    const int& dim, const int& p_size, const int& p_rank) :
  J_TREE(j_tree), J_MAX(j_max), VAL_NUM(val), VAL_NUM_I(ival), DIM_NUM(dim),
  TYPES_NUM(1<<dim),

  LEAVES( (1<<dim)- 1 ),

  par_size(p_size), par_rank(p_rank)
{
  
  PERIODIC = new int [dim];
  

  FINEST_MESH = new int [dim];
  
  for (int i=0; i<dim; ++i) {
    PERIODIC [i] = p[i];
    FINEST_MESH [i] =  m[i] << (j_max-1);
  }
}



Global_variables::~Global_variables () {
  delete [] PERIODIC;
#ifndef FIX_FINEST_MESH_DATABASE_TREE
  delete [] FINEST_MESH;
#endif
}

