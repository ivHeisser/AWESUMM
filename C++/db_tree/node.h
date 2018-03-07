/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/
#ifndef DATABASE_NODE_H
#define DATABASE_NODE_H

#include "../common_IDs.h"

namespace wlt_db {

class Type_level;

/*-----------------------------------------------------------------------------------------*/
/*  Node class                                                                             */
/*-----------------------------------------------------------------------------------------*/
class Node
{
 public:
  
#if TREE_VERSION == 0
  
#ifdef childclustering_MM
  int storage_array_marker;
#endif
  Value *val;                // function values
  int *ii;                   // coordinates: ix, iy, iz

  int *ival;                 // integer function values
  Type_level* tlp;           // The type-level list the node belongs to
  //union {         // NOTE: union causes problems with DB_finalize calling tlp_exclude
  //                // we may introduce flag not to use tlp at all for stand-alone visualization
  int tlp_index;           // index in level - wavelet type - facetype tlp array
  int vid;                 // VTK point number (for visualization only)
  //};
  ID id;                     // significance ID
  Node **leaves;             // array of pointers to node's children
  int num_leaves;            // maximum number of leaves
  Node* next_tlp;            // type-level pointers to the previous list element
  Node* prev_tlp;            // type-level pointers to the next list element
  int level;                 // internal level (root internal level is 0)

  Node (const ID id_in, const int DIM_NUM, const int coord_in[]);
  
  void rearrange_leaves (const int&, const int&);
  
  
#elif TREE_VERSION == 1
  
  Node* ptr;              // pointer to the other nodes
  int data_ptr;           // if data has been assigned
  Value *val;                // function values
#ifndef FIX_COORD_DATABASE_TREE
  int *ii;                   // coordinates: ix, iy, iz
#else
  int ii[DIM_MAX];
#endif
  
  Type_level* tlp;                // The type-level list the node belongs to
  //  union {
  int tlp_index;                // index in level - wavelet type - facetype tlp array
  int vid;                      // VTK point number (for visualization only)
  //  };
  Node* next_tlp;                 // type-level pointers to the previous list element
  Node* prev_tlp;                 // type-level pointers to the next list element

  int *ival;                 // integer function values
  ID id;                     // significance ID


  

#endif
  

  Node ();
  ~Node ();
  inline void set_element_of_value_vector (const int& pos, const Value& val_in) { val [pos] = val_in; }
  inline void set_element_of_ivalue_vector (const int& pos, const int& val_in) { ival [pos] = val_in; }
  inline Value* get_values () { return val; }
  inline int* get_ivalues () { return ival; }
  inline Type_level* get_tlp () { return tlp; }
  inline void set_tlp (Type_level* q) { tlp=q; }
  inline Node* get_child (const int ch) const {     //  return pointer to node's child
#if TREE_VERSION == 0
    return leaves[ch];
#else
    return ptr + ch;
#endif
  }
  
  void set_value_vector (const int& VAL_NUM, const int& VAL_NUM_I);
  void zero_value_vector (const int& VAL_NUM, const int& VAL_NUM_I);

  //void move_node (Node*, int*, Value*, int*, int, int, int, Memory_management*);
};



} // namespace wlt_db

#endif /* DATABASE_NODE_H */
