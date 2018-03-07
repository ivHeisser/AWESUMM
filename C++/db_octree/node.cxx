/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/

#include "node.h"
#include "type_level.h"

namespace wlt_db {

/*--------------------------------------------------------------------------------------------*/
/* Node of the tree                                                                           */
/*--------------------------------------------------------------------------------------------*/
// default empty node
#if TREE_VERSION == 0
Node::Node() :
  ii(0), val(0), ival(0), id(zero_id),
  tlp(0)
{}

#elif TREE_VERSION == 1

Node::Node() :
#ifndef FIX_COORD_DATABASE_TREE
  ii(0), 
#endif
  val(0), ival(0), id(0), tlp(0), ptr(0), data_ptr(0)
{}
#endif //TREE_VERSION





#if TREE_VERSION == 0
// default node with set ID and coordinates
Node::Node (const ID id_in, const int DIM_NUM, const int coord_in[]) :
  id(id_in), val(0), ival(0),
  tlp(0)
{
  ii = new int [DIM_NUM];                                           // coordinates
  int dim = DIM_NUM;
  while (dim--) {
    ii [dim] = coord_in [dim];
  }
}
#endif //TREE_VERSION




Node::~Node()
{
  if ( tlp )
    tlp->tlp_node_exclude (this);
  
#ifndef FIX_COORD_DATABASE_TREE
  delete[] ii;
#endif
  delete[] val;
  delete[] ival;
  id = 0;
  
  
#if TREE_VERSION == 0
#ifdef EBUG_SAFE
  int num_chi = 0;                 // test if children present
  for (int i=0; i<num_leaves; i++)
    if ( leaves[i] ) {
      delete leaves[i];
      num_chi ++;
    }
  if (num_chi)
    printf ("WARNING: ~Node(): recursive deletion\n");
#endif

#endif //TREE_VERSION
}



//#if TREE_VERSION == 0
void Node::set_value_vector (const int& VAL_NUM, const int& VAL_NUM_I)
{
  val = new Value [VAL_NUM];                      // Value vector initialization
  int i;
  for ( i=0; i<VAL_NUM; i++)
    val [i] = 0;
  ival = new int [VAL_NUM_I];
  for ( i=0; i<VAL_NUM_I; i++)
    ival [i] = 0;
}

void Node::zero_value_vector (const int& VAL_NUM, const int& VAL_NUM_I)
{
  if (!val) return;
  int i;
  for ( i=0; i<VAL_NUM; i++) val [i] = 0;
  for ( i=0; i<VAL_NUM_I; i++) ival [i] = 0;
}



//#elif TREE_VERSION == 1
//void Node::set_value_vector (const int& VAL_NUM, const int& VAL_NUM_I) {}
//void Node::zero_value_vector (const int& VAL_NUM, const int& VAL_NUM_I) {}
//#endif //TREE_VERSION



void Node::set_coordinates (int* ii_, const int DIM_NUM)
{
  for (int i=0; i<DIM_NUM; ++i)
    ii[i] = ii_[i]; 
}



} //namespace wlt_db
