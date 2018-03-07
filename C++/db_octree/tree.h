/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#ifndef DATABASE_TREE_H
#define DATABASE_TREE_H

#define MIN(a,b) (((a)<(b)) ? (a) : (b))

//#include "../common_IDs.h"       // common variables and constants
#include "type_level.h"          // Type_level link list
#include "node.h"                // Node
#include "global_variables.h"
#include "memory_management.h"
#include "forest.h"

#include "octree.h"


//#include <stdlib.h>  // JDR 
#include <cstdlib> // JDR 
#include <cstdio> // JDR 


#include <vector>
#include <bitset>

namespace wlt_db {

using std::vector;




/*-----------------------------------------------------------------------------------------*/
/*  Various optimization parameters                                                        */
/*-----------------------------------------------------------------------------------------*/
#define DIM_MAX 4                                   // Maximum possible dimension
//#define FIX_COORD_DATABASE_TREE                   // Static coordinate array Node.ii[]
//#define FIX_FINEST_MESH_DATABASE_TREE             // Static Global_variables and Forest.FINEST_MESH
//#define FIX_OPT1_FACTOR_DATABASE_TREE             // Static Forest.opt1_factor
//#define FIX_INDEX_ON_FINEST_MESH_DATABASE_TREE    // Static Forest.index_on_finest_mesh
// //#define FIX_DIM_LOOPS_DATABASE_TREE          // Set loops limits to 0:DIM_MAX




typedef unsigned long pointer_t;
#define Octree_AS 1



/*-----------------------------------------------------------------------------------------*/
/*  Tree class                                                                             */
/*-----------------------------------------------------------------------------------------*/
class Forest;
class Tree
{
 public:
  static int tsize;                           // largest spacing (in finest_mesh units)
  static int tsize_pos;                       // ...
  
  Tree (Node*, const int, Global_variables*, Forest*, Memory_management*, const int&);
  ~Tree ();
  int add_by_coordinates (const int[], Node*&, const int&, const int);
  P_SIZE test_by_coordinates_1 (const int[]);
  Value* test_by_coordinates_nonzero (const int* const);
  
  inline Node* get_root () const { return root; }
  inline int get_proc () const { return proc; }
  inline void set_proc (const int p) { proc = p; }
  
  
  Octree<Node*,Octree_AS> *o;      // Octree containing the pointers to the nodes
  
  void reshuffle (Node*);

 private:
  static Forest *f;
  static Global_variables *g;
  static Memory_management *m;
  Node *root;                      // root of the tree
  int proc;                        // which processor current tree belongs to

#if TREE_VERSION == 1
  static int DIM_NUM, J_MAX, J_TREE, VAL_NUM, VAL_NUM_I;
#endif
};



} // namespace wlt_db



#endif /* DATABASE_TREE_H */
