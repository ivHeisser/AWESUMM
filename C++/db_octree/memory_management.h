/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#ifndef DATABASE_MEMORY_MANAGEMENT_H
#define DATABASE_MEMORY_MANAGEMENT_H

#include "node.h"




//#define dynamicarray_MM //system_MM//childclustering_MM //dynamicarray_MM //system_MM//
#define system_MM
// system_MM              -  at the will of the operator new                               
// dynamicarray_MM        -  put nodes into huge array of a fixed size                     
// childclustering_MM     -  cluster parent with its children     
//#define EBUG_MM                     // DEBUG Memory management operations
//#define VERB_MM                     // PRINT Memory management info




namespace wlt_db {


/*-----------------------------------------------------------------------------------------*/
/*  Global memory management class                                                         */
/*-----------------------------------------------------------------------------------------*/
class Memory_management
{

 private:

  const int DIM_NUM, VAL_NUM, VAL_NUM_I;   // ... local copy of Global DIM_NUM, LEAVES

#if TREE_VERSION == 1
  const int QUAD;                          // ... == 2**DIM_NUM
#endif
  
#ifdef dynamicarray_MM
  const int NODES_IN_CHUNK;            // log2 of maximum number of nodes in a single chunk of memory
  Node* node;                        // internal storage
  int* ii;                           // ...
  Value* val;                        // ...
  int* ival;                         // ...
  int running_edge_filled;      // the next after the last filled element of the internal storage
  int running_edge_free;        // the next after the last element of free array
  int* free;                         // internal list of free storage
#endif

#ifdef childclustering_MM
  bool IS_ODD;                 // == (J_MAX - J_TREE + 1) & 1
#endif


 public:

#if TREE_VERSION == 0  

  void deallocate_node (Node*);
  Node* allocate_node ();
  ~Memory_management ();
  Memory_management (const int&, const int&, const int&,
		     const int&, const int&);
    
#elif TREE_VERSION == 1

  void deallocate_node (Node*);
  Node* allocate_node ();
  Memory_management (const int&, const int&, const int&, const int&, const int&);
  ~Memory_management ();
  void deallocate_nodes (Node*);
  Node* allocate_nodes ();
#ifdef childclustering_MM
  void deallocate_nodes (Node*, const int&);
  Node* allocate_nodes (const int&, Node*&, const int root_ch_index=0);
#endif
 private:
  Node* allocate_group_of_nodes (const int&);

#endif /* TREE_VERSION */

};



} // namespace wlt_db



#endif /* DATABASE_MEMORY_MANAGEMENT_H */
