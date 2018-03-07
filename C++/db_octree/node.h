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

/* #include <boost/archive/text_oarchive.hpp> */
/* #include <boost/archive/text_iarchive.hpp> */
/* #include <iostream> */
/* #include <sstream> */

namespace wlt_db {
  
class Type_level;

/*-----------------------------------------------------------------------------------------*/
/*  Node class                                                                             */
/*-----------------------------------------------------------------------------------------*/
class Node
{
 public:
  ID id;                     // significance ID
  Value *val;                // function values
  int *ival;                 // integer function values
#ifndef FIX_COORD_DATABASE_TREE
  int *ii;                   // coordinates: ix, iy, iz
#else
  int ii[DIM_MAX];
#endif

  Type_level* tlp;           // The type-level list the node belongs to
  Node* next_tlp;            // type-level pointers to the previous list element
  Node* prev_tlp;            // type-level pointers to the next list element
  //union {         // NOTE: union causes problems with DB_finalize calling tlp_exclude
  //                // we may introduce flag not to use tlp at all for stand-alone visualization
  int tlp_index;           // index in level - wavelet type - facetype tlp array
  //int vid;                 // VTK point number (for visualization only)
  //};
   

#if TREE_VERSION == 0
  
#ifdef childclustering_MM
  int storage_array_marker;
#endif
  //Node **leaves;             // array of pointers to node's children
  //int num_leaves;            // maximum number of leaves
  //int level;                 // internal level (root internal level is 0)

  Node (const ID id_in, const int DIM_NUM, const int coord_in[]);
  
  //void rearrange_leaves (const int&, const int&);
  
  
#elif TREE_VERSION == 1
  
  Node* ptr;              // pointer to the other nodes
  int data_ptr;           // if data has been assigned
#endif
  


  Node ();
  ~Node ();
  inline void set_element_of_value_vector (const int& pos, const Value& val_in) { val [pos] = val_in; }
  inline void set_element_of_ivalue_vector (const int& pos, const int& val_in) { ival [pos] = val_in; }
  inline Value* get_values () { return val; }
  inline int* get_ivalues () { return ival; }
  inline Type_level* get_tlp () { return tlp; }
  inline void set_tlp (Type_level* q) { tlp=q; }

/*   inline Node* get_child (const int ch) const {     //  return pointer to node's child */
/* #if TREE_VERSION == 0 */
/*     return leaves[ch]; */
/* #else */
/*     return ptr + ch; */
/* #endif */
/*   } */
  
  void set_value_vector (const int& VAL_NUM, const int& VAL_NUM_I);
  void zero_value_vector (const int& VAL_NUM, const int& VAL_NUM_I);
  
  void set_coordinates (int* ii_, const int DIM_NUM);
  int* get_coordinates () const { return ii; }
  
  //void move_node (Node*, int*, Value*, int*, int, int, int, Memory_management*);



/*   // I/O etc. */
/*   friend class boost::serialization::access; */
/*   template <typename Archive> */
/*     void serialize(Archive &ar, const unsigned int version) { */
/*     ar & ii & val & ival; } */
  
  
};


} //namespace wlt_db

#endif /* DATABASE_NODE_H */
