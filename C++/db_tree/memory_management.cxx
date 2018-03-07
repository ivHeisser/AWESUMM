/*----------------------------------------------------------------*/
/*     Tree Structured Database                                   */
/*                                                                */
/*     Developed by Alexei Vezolainen                             */
/*                                                                */
/*     Please respect all the time and work                       */
/*     that went into the development of the code.                */
/*                                                                */
/*----------------------------------------------------------------*/

#include "memory_management.h"
#include "type_level.h"

namespace wlt_db {

/*---------------------------------------------------------------------------------------------------*/
/*  Global memory management class                                                                   */
/*---------------------------------------------------------------------------------------------------*/
//=====================================================================================================
#ifdef childclustering_MM
//=====================================================================================================

#if TREE_VERSION == 0

Memory_management::Memory_management (const int& dim, const int& f_num, const int& if_num,
				      const int& a_tmp, const int& b_tmp) :
  DIM_NUM(dim), VAL_NUM(f_num), VAL_NUM_I(if_num) {
#ifdef VERB_MM
  printf ("# MEMORY MANAGEMENT: childclustering_MM\n");
#endif
}
Memory_management::~Memory_management () {}
Node* Memory_management::allocate_node () {}
void Memory_management::deallocate_node (Node* n) {}

#elif TREE_VERSION == 1

Memory_management::Memory_management (const int& dim, const int& f_num, const int& if_num,
				      const int& jtree, const int& jmax) :
  DIM_NUM(dim), QUAD(1<<dim), VAL_NUM(f_num), VAL_NUM_I(if_num),
  IS_ODD((jmax - jtree + 1) & 1) {
#ifdef VERB_MM
  printf ("# MEMORY MANAGEMENT: childclustering_MM\n");
#endif
#ifdef EBUG_MM
  printf ("$\tsizeof(Node) = %d\n",sizeof(Node));
  Node *n = new Node[5];
  printf ("n - %x\n",n);
  printf ("n[0] - %x\n",&n[0]);
  printf ("n[1] - %x\n",&n[1]);
  Node* ptr = &n[0];
  printf ("ptr - %x\n",ptr);
  printf ("ptr+1 - %x\n",ptr+1);
  delete [] n;
//   exit(1);
#endif //EBUG_MM
}

Memory_management::~Memory_management () {}

// allocate tree root (Forest usage only!)
inline Node* Memory_management::allocate_node () {
  int num_of_nodes = 1;                            // allocate standalone tree root
  if (!IS_ODD)
    num_of_nodes += QUAD;                          // allocate tree root + QUAD first level nodes
  return allocate_group_of_nodes (num_of_nodes);
}

// internal function to allocate selected number of nodes
inline Node* Memory_management::allocate_group_of_nodes (const int& num_of_nodes) {
  Node* n = new Node [num_of_nodes];
  for (int ch=0; ch<num_of_nodes; ++ch) {
    n[ch].id = intermediate_id;
#ifndef FIX_COORD_DATABASE_TREE
    n[ch].ii = new int [DIM_NUM];
#endif //FIX_COORD_DATABASE_TREE
    n[ch].val = new Value [VAL_NUM];
    n[ch].ival = new int [VAL_NUM_I];
    int i;
    for ( i=0; i<VAL_NUM;   ++i) n[ch].val [i] = 0.0;
    for ( i=0; i<VAL_NUM_I; ++i) n[ch].ival [i] = 0;
  }
#ifdef EBUG_MM
  printf ("$\tallocated : Nodes[%d] at %x\n",num_of_nodes,n);
#endif //EBUG_MM
  return n;
}


inline Node* Memory_management::allocate_nodes () { return 0; } // dummy function for childclustering_MM

inline Node* Memory_management::allocate_nodes  // allocate regular group of the nodes
( const int& root_lev,                          // level of the root for the children to be allocated
  Node* & root,                                 // the root ...
  const int root_ch_index                       // the child index of the root itself
  )
{
  if (IS_ODD == (root_lev & 1)) {
#ifdef EBUG_MM
    printf ("$\tallocate_nodes () : storage for children of %x has been already reserved\n",root);


    if (!root_lev) printf ("$\tRET = root+1 = %x\n",root+1);
    else printf ("$\tRET = root+%d-%d = %d = %x\n",QUAD*(root_ch_index+1),root_ch_index,
		 QUAD*(root_ch_index+1) - root_ch_index,root + QUAD*(root_ch_index+1) - root_ch_index);
#endif //EBUG_MM
    // -----------------------------------------------------------------------------------------------------
    // IS_ODD == true : 0 12 34 56 : root_lev&1 == true <--> storage for children has been already reserved
    // IS_OLD == false : 01 23 45 : root_lev&1 == false ..........
    // -----------------------------------------------------------------------------------------------------
    if (!root_lev) // root is the tree root
      //              which is allocated as [root][ ][ ][ ][ ]
      //              so return pointer to the first node in QUAD array of the next level nodes
      return root + 1;
    //                root in a regular root (e.g. the marked one of level 4) : [01] [23] [45]
    //                which is allocated as [ |x| | ][ | | | ] [ | | | ][ | | | ][ | | | ]
    //                (child index of the marked root is root_ch_index == summ == 1 in this example)
    //                so return the position of the first node in the respective QUAD array
    return root + QUAD*(root_ch_index+1) - root_ch_index;
  } else {
#ifdef EBUG_MM
    printf ("$\tallocate_nodes () : children of %x has to be allocated as [%d]\n$\tRET = ...\n",
	    root,QUAD*QUAD+QUAD);
#endif //EBUG_MM
    // -----------------------------------------------------------------------------------------------------
    // children has to be allocated
    // -----------------------------------------------------------------------------------------------------
    if (!root_lev) // root is the tree root
      //              which is allocated as [root]
      //              so we need to reserve the next pair of levels : QUAD*(QUAD+1) nodes
      return allocate_group_of_nodes (QUAD*QUAD+QUAD);
    //                root in a regular root (e.g. of level 3) : [01] [23],
    //                so we need to reserve space for [45]
    //                as [4444][5555][5555][5555][5555]
    return allocate_group_of_nodes (QUAD*QUAD+QUAD);
  }
  return 0;
}

inline void Memory_management::deallocate_nodes   // delete regular nodes (clean_forest usage only!)
( Node* n,                                        // the main node to delete
  const int& n_lev                                // the level of the node to delete
  )
{
  if (IS_ODD == (n_lev & 1)) {
#ifdef EBUG_MM
    printf ("$\tdeallocate_nodes () : %x : remove it from link-lists only\n",n);
    printf ("$\tn->ptr = %x, n->data_ptr=%d\n",n->ptr, n->data_ptr);
#endif //EBUG_MM
    // -----------------------------------------------------------------------------------------------------
    // we are not allowed to delete that node with space reserved for its children
    // e.g. one of level 4, which was allocated as [44x4][5555][5555][5555][5555]
    // -----------------------------------------------------------------------------------------------------
    n->ptr = 0;                     // set flag, so it will be treated as newly created without children
    
    if ( n->tlp )                   // remove it from lists
      n->tlp->tlp_node_exclude (n);
    
    n->data_ptr = 0;  // set flag, so it will be treated as newly created, so
    //                   its coordinates will be redundantly rewritten in add_by_coordinates
  } else {
#ifdef EBUG_MM
    printf ("$\tdeallocate_nodes () : %x : delete children and remove it from link-lists\n",n);
    printf ("$\tn->ptr = %x, n->data_ptr=%d\n",n->ptr, n->data_ptr);
#endif //EBUG_MM
    // -----------------------------------------------------------------------------------------------------
    // it is a child attached to parent remove it from link-lists and remove space for its own children
    // e.g. one of level 5, which was allocated as [4444][5555][5555][5555][55x5]
    // -----------------------------------------------------------------------------------------------------
    if (n->ptr) {                   // delete node's own children
      delete [] n->ptr;
      n->ptr = 0;
    }
    
    if ( n->tlp )                   // remove it from lists
      n->tlp->tlp_node_exclude (n);
    
    n->data_ptr = 0;                // set flag, so it will be treated as newly created, so its
    //                                 coordinates will be redundantly rewritten in add_by_coordinates
  }
}

inline void Memory_management::deallocate_nodes (Node* n) {}  // dummy function for childclustering_MM
inline void Memory_management::deallocate_node (Node* n) { delete [] n; }  // delete tree root (~Tree usage only!)


#endif //TREE_VERSION


//=====================================================================================================
#elif defined dynamicarray_MM
//=====================================================================================================

#if TREE_VERSION == 0

Memory_management::Memory_management (const int& dim, const int& f_num, const int& if_num,
				      const int& a_tmp, const int& b_tmp) :
  DIM_NUM(dim), VAL_NUM(f_num), VAL_NUM_I(if_num), NODES_IN_CHUNK(20),
  running_edge_free(0), running_edge_filled(0)
{
#ifdef VERB_MM
  printf ("# MEMORY MANAGEMENT: dynamicarray_MM\n");
#endif
  // set maximum number of nodes in the internal storage
  // initialize running edges
  
  ival = new int [if_num<<NODES_IN_CHUNK];   // allocate internal storage
  val = new Value [f_num<<NODES_IN_CHUNK];
  ii = new int      [dim<<NODES_IN_CHUNK];
  node = new Node     [1<<NODES_IN_CHUNK];
  free = new int      [1<<NODES_IN_CHUNK];   // allocate list of free elements

  int delta_test,
    delta = (int) ( (pointer_t) &node[1] - (pointer_t) &node[0] );
  for (int i=2; i<1<<NODES_IN_CHUNK; i++) {       // validate node array allignment
    delta_test = (pointer_t) &node[i] - (pointer_t) &node[i-1];
    if ((delta<0)||(delta_test != delta)) {
      std::cout << "WARNING! Alignment of node array look strange, "
		<< "deallocate_node() will work unproperly.\nProgram terminated\n";
      exit(1);
    }
  }
}
Memory_management::~Memory_management () {
  delete [] ival;
  delete [] val;
  delete [] ii;
  delete [] node;
  delete [] free;
}
Node* Memory_management::allocate_node () {
  int index;
  if (running_edge_free) {                                               // take space from free list
    running_edge_free --;
    index = free [running_edge_free];                                    // index of an empty cell
  } else {                                                               // take space from filled list
    if (running_edge_filled==(1<<NODES_IN_CHUNK)) {                            // check overflow
      std::cout << "More than " << 1<<NODES_IN_CHUNK
		<< " nodes allocated.\nProgram terminated\n";
      exit(1);
    }
    index = running_edge_filled;
  }
  Node* n = &node[index];
  n->id = intermediate_id;
  n->ii = &ii[index*DIM_NUM];
  n->val = &val[index*VAL_NUM];
  n->ival = &ival[index*VAL_NUM_I];
  running_edge_filled ++;
  int i;
  for ( i=0; i<VAL_NUM;   i++)  n->val [i] = 0;
  for ( i=0; i<VAL_NUM_I; i++) n->ival [i] = 0;
  return n;
}
void Memory_management::deallocate_node (Node* n) {
  int index = (int) ((pointer_t) n - (pointer_t) &node[0]);              // array index of the node
  free [running_edge_free] = index;                                      // store the index
  running_edge_free ++;
}


#elif TREE_VERSION == 1

Memory_management::Memory_management (const int& dim, const int& f_num, const int& if_num,
				      const int& j_tree, const int& j_max) :
  DIM_NUM(dim), VAL_NUM(f_num), VAL_NUM_I(if_num), NODES_IN_CHUNK(20),
  running_edge_free(0), running_edge_filled(0)
{
#ifdef VERB_MM
  printf ("# MEMORY MANAGEMENT: dynamicarray_MM\n");
#endif
  // set maximum number of nodes in the internal storage
  // initialize running edges
  
  ival = new int [if_num<<NODES_IN_CHUNK];   // allocate internal storage
  val = new Value [f_num<<NODES_IN_CHUNK];
#ifndef FIX_COORD_DATABASE_TREE
  ii = new int      [dim<<NODES_IN_CHUNK];
#endif //FIX_COORD_DATABASE_TREE
  node = new Node     [1<<NODES_IN_CHUNK];
  free = new int      [1<<NODES_IN_CHUNK];   // allocate list of free elements

  int delta_test,
    delta = (int) ( (pointer_t) &node[1] - (pointer_t) &node[0] );
  for (int i=2; i<1<<NODES_IN_CHUNK; i++) {       // validate node array allignment
    delta_test = (pointer_t) &node[i] - (pointer_t) &node[i-1];
    if ((delta<0)||(delta_test != delta)) {
      std::cout << "WARNING! Alignment of node array look strange, "
		<< "deallocate_node () will work unproperly.\nProgram terminated\n";
      exit(1);
    }
  }
}
Memory_management::~Memory_management () {
  delete [] ival;
  delete [] val;
#ifndef FIX_COORD_DATABASE_TREE
  delete [] ii;
#endif //FIX_COORD_DATABASE_TREE
  delete [] node;
  delete [] free;
}
inline Node* Memory_management::allocate_node () {
  int index;
  if (running_edge_free) {                                               // take space from free list
    running_edge_free --;
    index = free [running_edge_free];                                    // index of an empty cell
  } else {                                                               // take space from filled list
    if (running_edge_filled==(1<<NODES_IN_CHUNK)) {                            // check overflow
      std::cout << "More than " << 1<<NODES_IN_CHUNK
		<< " nodes allocated.\nProgram terminated\n";
      exit(1);
    }
    index = running_edge_filled;
  }
  Node* n = &node[index];
  n->id = intermediate_id;
#ifndef FIX_COORD_DATABASE_TREE
  n->ii = &ii[index*DIM_NUM];
#endif //FIX_COORD_DATABASE_TREE
  n->val = &val[index*VAL_NUM];
  n->ival = &ival[index*VAL_NUM_I];
  running_edge_filled ++;
  int i;
  for ( i=0; i<VAL_NUM;   i++)  n->val [i] = 0;
  for ( i=0; i<VAL_NUM_I; i++) n->ival [i] = 0;
  return n;
}
inline void Memory_management::deallocate_node (Node* n) {
  int index = (int) ((pointer_t) n - (pointer_t) &node[0]);              // array index of the node
  free [running_edge_free] = index;                                      // store the index
  running_edge_free ++;
}


#endif //TREE_VERSION


//=====================================================================================================
#elif defined system_MM
//=====================================================================================================


#if TREE_VERSION == 0

Memory_management::Memory_management (const int& dim, const int& f_num, const int& if_num,
				      const int& a_tmp, const int& b_tmp) :
  DIM_NUM(dim), VAL_NUM(f_num), VAL_NUM_I(if_num)
{
#ifdef VERB_MM
  printf ("# MEMORY MANAGEMENT: system_MM\n");
#endif
}

Memory_management::~Memory_management () {}

Node* Memory_management::allocate_node ()
{
  Node* n = new Node;
  n->id = intermediate_id;
  n->ii = new int [DIM_NUM];
  n->val = new Value [VAL_NUM];
  n->ival = new int [VAL_NUM_I];
  int i;
  for ( i=0; i<VAL_NUM;   i++)  n->val [i] = 0.0;
  for ( i=0; i<VAL_NUM_I; i++) n->ival [i] = 0;

  n->tlp_index = -1; // provoke error

  return n;
}

void Memory_management::deallocate_node (Node* n)
{ 
  delete n;
}


#elif TREE_VERSION == 1


Memory_management::Memory_management (const int& dim, const int& f_num, const int& if_num,
				      const int& j_tree, const int& j_max) :
  DIM_NUM(dim), QUAD(1<<dim), VAL_NUM(f_num), VAL_NUM_I(if_num) {
#ifdef VERB_MM
  printf ("# MEMORY MANAGEMENT: system_MM\n");
#endif
}

Memory_management::~Memory_management () {}

Node* Memory_management::allocate_node () {   // used to allocate tree roots in Forest()
  Node* n = new Node;
  n->id = intermediate_id;
#ifndef FIX_COORD_DATABASE_TREE
  n->ii = new int [DIM_NUM];
#endif //FIX_COORD_DATABASE_TREE
  n->val = new Value [VAL_NUM];
  n->ival = new int [VAL_NUM_I];
  int i;
  for ( i=0; i<VAL_NUM;   i++)  n->val [i] = 0.0;
  for ( i=0; i<VAL_NUM_I; i++) n->ival [i] = 0;
  return n;
}

Node* Memory_management::allocate_nodes () {
  Node* n = new Node [QUAD];
  for (int ch=0; ch<QUAD; ++ch) {
    n[ch].id = intermediate_id;
#ifndef FIX_COORD_DATABASE_TREE
    n[ch].ii = new int [DIM_NUM];
#endif //FIX_COORD_DATABASE_TREE
    n[ch].val = new Value [VAL_NUM];
    n[ch].ival = new int [VAL_NUM_I];
    int i;
    for ( i=0; i<VAL_NUM;   ++i) n[ch].val [i] = 0.0;
    for ( i=0; i<VAL_NUM_I; ++i) n[ch].ival [i] = 0;
  }
  return n;
}

void Memory_management::deallocate_node (Node* n) { delete n; }
void Memory_management::deallocate_nodes (Node* n) {
  //printf ("n->ptr = %x, n->data_ptr=%d\n",n->ptr, n->data_ptr);
  if (n->ptr) {                      // delete QUAD children of the node
    delete [] n->ptr;
    n->ptr = 0;
  }
  
  n->data_ptr = 0;  // set flag, so it will be treated as newly created, so
  //                   its coordinates will be redundantly rewritten in add_by_coordinates
  //                   and its values be zeroed there.
  
  if ( n->tlp )                      // remove from lists
    n->tlp->tlp_node_exclude (n);
}
#endif //TREE_VERSION


//=====================================================================================================
#else
#error "Please define memory management style"
#endif
//=====================================================================================================



} // namespace wlt_db


