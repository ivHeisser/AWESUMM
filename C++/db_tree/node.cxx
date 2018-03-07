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
  ii(0), val(0), ival(0), num_leaves(0), level(0), id(zero_id), leaves(0),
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
  id(id_in), val(0), ival(0), num_leaves(0), level(0), leaves(0),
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
  if (leaves)
    delete[] leaves;
#endif //TREE_VERSION
}





#if TREE_VERSION == 0
// increase number of leaves
void Node::rearrange_leaves (const int& LEAVES, const int& max_required) {
  if (this->num_leaves == 0) {
    num_leaves = LEAVES + max_required;
    leaves = new Node* [num_leaves];
    int i = num_leaves;
    do {
      i --;
      leaves[i] = 0;
    } while (i);
  } else {
    int new_num_leaves = LEAVES + max_required;
    Node **new_leaves = new Node* [new_num_leaves];
    int i = num_leaves;
    do {
      i --;
      new_leaves [i] = leaves [i];
    } while (i);
    for (i=num_leaves; i<new_num_leaves; i++)
      new_leaves[i] = 0;
    delete[] leaves;
    this->leaves = new_leaves;
    this->num_leaves = new_num_leaves;
  }
}
#endif //TREE_VERSION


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





// void Node::move_node (Node* n_new, int* ii_new, Value* val_new, int* ival_new,
// 			     int VAL_NUM, int VAL_NUM_I, int DIM_NUM, Memory_management* m)
//   /*  move this node to n_new  */
// {
// #if TREE_VERSION == 0
  
// #ifdef system_MM
//   return;
// #endif
//   if ((val==0)||(ival==0)||(ii==0)) {
//     cout << " noninitialized array of val or ival or ii: " << val << " " << ival << " " << ii << endl;
//     exit(1);
//   }
  
//   n_new->val = val_new;                                      // copy separately allocated data
//   int i;
//   for ( i=0; i<VAL_NUM; i++) n_new->val[i] = val[i];
//   n_new->ival = ival_new;
//   for ( i=0; i<VAL_NUM_I; i++) n_new->ival[i] = ival[i];
//   n_new->ii = ii_new;
//   for ( i=0; i<DIM_NUM; i++) n_new->ii[i] = ii[i];        // ...
  
//   n_new->id = id;                                            // copy internal to node variables
//   n_new->level = level;

//   Type_level* old_node_tlp = tlp;
//   if (tlp != 0) {
//     tlp->tlp_node_exclude (this);             // exclude and set tlp=0
//     old_node_tlp->tlp_node_include_b (n_new); // include into required TLP
//   }

//   if (num_leaves) {
//     n_new->num_leaves = num_leaves;
//     n_new->leaves = new Node* [num_leaves];
//     int i = num_leaves;
//     do {
//       i --;
//       n_new->leaves[i] = leaves[i];
//     } while (i);
//   }                                                          // ...
  
//   m->deallocate_node (this);
// #else //TREE_VERSION
//   terminate ("Node::move_node()");
// #endif //TREE_VERSION
// }



} // namespace wlt_db


